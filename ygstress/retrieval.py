"""Bounded public-data broker. Keys stay outside Claude and scientific containers."""
from __future__ import annotations
import errno
import hashlib
import http.client
import json
import os
from pathlib import Path
import re
import shutil
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from .common import read_json, write_json, now, sha256, safe_path


REASONS = {
    "missing_metadata", "missing_controls", "missing_genome", "age_ambiguity",
    "insufficient_precision", "contradictory_sources", "technical_failure", "replication_gap"
}
KINDS = ("ncbi_search", "ncbi_summary", "ncbi_sra_xml", "ena_runs", "europepmc_search",
         "europepmc_fulltext", "doi_metadata", "download", "local_file")
ENTREZ_DATABASES = ("sra", "gds", "pubmed", "assembly", "bioproject", "biosample")
DEFAULT_HOSTS = [
    "eutils.ncbi.nlm.nih.gov", "api.ncbi.nlm.nih.gov", "ftp.ncbi.nlm.nih.gov",
    "sra-download.ncbi.nlm.nih.gov", "www.ncbi.nlm.nih.gov",
    "www.ebi.ac.uk", "ftp.sra.ebi.ac.uk", "ftp.ensemblgenomes.ebi.ac.uk",
    "ftp.ensembl.org", "rest.uniprot.org", "www.ensembl.org",
    "www.ensemblgenomes.org", "www.phytozome.net", "europepmc.org",
    "www.europepmc.org", "api.crossref.org", "api.openalex.org",
    "sra-pub-run-odp.s3.amazonaws.com"
]
TRANSFER_ERRORS = (OSError, http.client.HTTPException)
LOCAL_DISK_ERRORS = (errno.ENOSPC, errno.EDQUOT, errno.EACCES, errno.EROFS)
ENA_DEFAULT_FIELDS = ("study_accession", "sample_accession", "run_accession", "scientific_name", "tax_id",
                      "library_strategy", "library_source", "library_selection", "library_layout",
                      "instrument_platform", "fastq_ftp", "fastq_md5", "fastq_bytes")
ENA_OPTIONAL_FIELDS = ("secondary_study_accession", "secondary_sample_accession", "experiment_accession",
                       "sample_alias", "sample_title", "experiment_title", "library_name",
                       "instrument_model", "read_count", "base_count", "first_public")


def announced_total(response, offset):
    """Full object size announced by the server (Content-Range of a 206, or offset + Content-Length)."""
    headers = getattr(response, "headers", None)
    if headers is None:
        return None
    match = re.fullmatch(r"bytes \d+-\d+/(\d+)", str(headers.get("Content-Range", "")).strip())
    if match and getattr(response, "status", None) == 206:
        return int(match.group(1))
    length = str(headers.get("Content-Length", "")).strip()
    if length.isdigit():
        return (offset if getattr(response, "status", None) == 206 else 0) + int(length)
    return None


class PartialTransfer(RuntimeError):
    """A transfer stopped after its retries; the received bytes stay on disk for resumption."""


def check_url(url, hosts):
    parsed = urllib.parse.urlsplit(url)
    if parsed.scheme != "https" or parsed.username or parsed.password or parsed.fragment:
        raise ValueError("Only credential-free HTTPS archive URLs are allowed")
    if parsed.port not in (None, 443) or parsed.hostname not in hosts:
        raise ValueError("Archive host is outside the configured allow-list: " + str(parsed.hostname))
    return url


class SafeRedirect(urllib.request.HTTPRedirectHandler):
    def __init__(self, hosts):
        super().__init__()
        self.hosts = hosts

    def redirect_request(self, req, fp, code, msg, headers, newurl):
        check_url(newurl, self.hosts)
        return super().redirect_request(req, fp, code, msg, headers, newurl)


class Broker:
    def __init__(self, root, policy, *, opener=None, sleep=time.sleep):
        self.root, self.policy = Path(root).resolve(), policy
        contact = policy.get("contact_email") or ""
        # The address travels in an HTTP header, which only carries ASCII; check it before any paid call.
        if contact and not re.fullmatch(r"[A-Za-z0-9._%+\-]+@[A-Za-z0-9.\-]+\.[A-Za-z]{2,}", contact):
            raise ValueError("retrieval.contact_email in project.local.json is not a plain ASCII e-mail address "
                             "(check for a stray non-Latin character or space)")
        self.root.mkdir(parents=True, exist_ok=True)
        self.state_path = self.root / "retrieval_ledger.json"
        self.state = read_json(self.state_path) if self.state_path.exists() else {
            "network_requests": 0, "bytes_received": 0, "records": []
        }
        self.hosts = list(policy.get("allowed_hosts", DEFAULT_HOSTS))
        self.opener = opener or urllib.request.build_opener(SafeRedirect(self.hosts))
        self.sleep, self.last_request = sleep, 0.0
        # Several transfers may run at once (streamed processing prefetches the next unit).
        self.lock = threading.RLock()

    def _save(self):
        with self.lock:
            write_json(self.state_path, self.state)

    def _backoff(self, attempt):
        return min(2 ** (attempt + 1), float(self.policy.get("max_backoff_seconds", 30)))

    def _agent(self):
        contact = self.policy.get("contact_email")
        return "YoungGeneStressResearch/1.1" + (" (mailto:" + contact + ")" if contact else "")

    def _network(self, url, maximum, offset=0):
        check_url(url, self.hosts)
        for attempt in range(self.policy.get("retries", 2) + 1):
            with self.lock:
                if self.state["network_requests"] >= self.policy["max_requests"]:
                    raise RuntimeError("Archive request allowance exhausted")
                if self.state["bytes_received"] >= self.policy["max_download_bytes"]:
                    raise RuntimeError("Archive byte allowance exhausted")
                wait = 1 / self.policy.get("requests_per_second", 2) - (time.monotonic() - self.last_request)
                if wait > 0:
                    self.sleep(wait)
                self.last_request = time.monotonic()
                self.state["network_requests"] += 1
                self._save()
            headers = {"User-Agent": self._agent()}
            if offset:
                headers["Range"] = "bytes=%d-" % offset
            parsed = urllib.parse.urlsplit(url)
            if parsed.hostname == "eutils.ncbi.nlm.nih.gov" and len(url) > 1800:
                # Long ID lists exceed the URL limit (HTTP 414); Entrez accepts the same parameters by POST.
                headers["Content-Type"] = "application/x-www-form-urlencoded"
                request = urllib.request.Request(url.split("?", 1)[0], data=parsed.query.encode("ascii"),
                                                 headers=headers, method="POST")
            else:
                request = urllib.request.Request(url, headers=headers)
            try:
                return self.opener.open(request, timeout=self.policy.get("timeout_seconds", 45))
            except urllib.error.HTTPError as exc:
                if exc.code not in (429, 500, 502, 503, 504) or attempt == self.policy.get("retries", 2):
                    raise RuntimeError("Archive returned HTTP " + str(exc.code)) from None
                retry = exc.headers.get("Retry-After", "")
                delay = min(float(retry) if retry.isdigit() else 2 ** (attempt + 1), 30)
                self.sleep(delay)
            except urllib.error.URLError:
                # Also name resolution (DNS) failures: wait with a growing pause, the outage is usually brief.
                if attempt == self.policy.get("retries", 2):
                    raise RuntimeError("Archive connection failed; credentials and URLs omitted from error") from None
                self.sleep(self._backoff(attempt))

    def build_request(self, request):
        kind = request.get("kind")
        if kind not in KINDS:
            raise ValueError("Unknown archive operation %r; use one of: %s" % (kind, ", ".join(KINDS)))
        if request.get("reason") not in REASONS:
            raise ValueError("Evidence requests need a permitted scientific or technical gap, not a desired result; "
                             "reason must be one of: " + ", ".join(sorted(REASONS)))
        if not str(request.get("selection_rationale", "")).strip():
            raise ValueError("Record an outcome-independent selection rationale for every archive request")
        if kind in ("ncbi_search", "ncbi_summary", "ncbi_sra_xml"):
            db = request.get("db", "sra")
            if db not in ENTREZ_DATABASES:
                raise ValueError("Unsupported Entrez database; use one of: " + ", ".join(ENTREZ_DATABASES))
            parameters = {"db": db, "tool": "YoungGeneStressResearch"}
            if self.policy.get("contact_email"):
                parameters["email"] = self.policy["contact_email"]
            if os.environ.get("NCBI_API_KEY"):
                parameters["api_key"] = os.environ["NCBI_API_KEY"]
            if kind == "ncbi_search":
                query = str(request.get("query", ""))
                if not query or len(query) > 2000:
                    raise ValueError("Invalid archive query")
                parameters.update(term=query, retmode="json",
                                  retmax=max(1, min(int(request.get("retmax", 100)), 500)),
                                  retstart=max(0, int(request.get("retstart", 0))))
                endpoint, suffix = "esearch.fcgi", ".json"
            else:
                identifiers = request.get("ids")
                if not identifiers or len(identifiers) > 500 or not all(str(x).isdigit() for x in identifiers):
                    raise ValueError("Entrez retrieval requires a bounded list of returned numeric IDs")
                parameters["id"] = ",".join(map(str, identifiers))
                if kind == "ncbi_summary":
                    endpoint, suffix = "esummary.fcgi", ".json"
                    parameters["retmode"] = "json"
                else:
                    if db != "sra":
                        raise ValueError("SRA XML retrieval requires db=sra")
                    endpoint, suffix = "efetch.fcgi", ".xml"
                    parameters["retmode"] = "xml"
            url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/" + endpoint + "?" + urllib.parse.urlencode(parameters)
        elif kind == "ena_runs":
            accession = str(request.get("accession", ""))
            if not re.fullmatch(r"(?:[SED]R[APRX]|PRJ(?:NA|EB|DB))\d+", accession):
                raise ValueError("Unrecognized archive accession")
            extra = request.get("extra_fields", [])
            if not isinstance(extra, list) or any(x not in ENA_OPTIONAL_FIELDS for x in extra):
                raise ValueError("extra_fields may only name: " + ", ".join(ENA_OPTIONAL_FIELDS))
            fields = ",".join(ENA_DEFAULT_FIELDS + tuple(dict.fromkeys(extra)))
            url = "https://www.ebi.ac.uk/ena/portal/api/filereport?" + urllib.parse.urlencode({
                "accession": accession, "result": "read_run", "fields": fields,
                "format": "tsv", "download": "false"
            })
            suffix = ".tsv"
        elif kind == "europepmc_search":
            if not str(request.get("query", "")).strip():
                raise ValueError("Invalid literature query")
            url = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode({
                "query": request["query"], "format": "json", "resultType": "core",
                "pageSize": max(1, min(int(request.get("page_size", 50)), 100))
            })
            suffix = ".json"
        elif kind == "europepmc_fulltext":
            if not re.fullmatch(r"PMC\d+", str(request.get("pmcid", ""))):
                raise ValueError("A returned PMCID is required")
            url = "https://www.ebi.ac.uk/europepmc/webservices/rest/" + request["pmcid"] + "/fullTextXML"
            suffix = ".xml"
        elif kind == "doi_metadata":
            if not re.fullmatch(r"10\.\d{4,9}/\S+", str(request.get("doi", ""))):
                raise ValueError("A syntactically valid DOI is required")
            url = "https://api.crossref.org/works/" + urllib.parse.quote(request["doi"], safe="")
            suffix = ".json"
        elif kind == "local_file":
            name = str(request.get("name", ""))
            source = safe_path(self._user_dir(), name, must_exist=True)
            return None, (source.suffix[:12] or ".bin")
        else:
            url = str(request.get("url", ""))
            secret_names = {"api_key", "apikey", "token", "access_token", "key", "signature", "x-amz-signature"}
            if any(key.lower() in secret_names for key, _ in urllib.parse.parse_qsl(urllib.parse.urlsplit(url).query)):
                raise ValueError("Only public downloads without credential query parameters are supported")
            suffix = Path(urllib.parse.urlsplit(url).path).suffix[:12] or ".bin"
        check_url(url, self.hosts)
        return url, suffix

    def _user_dir(self):
        folder = self.policy.get("user_supplied_dir")
        if not folder or not Path(folder).is_dir():
            raise ValueError("No user-supplied folder is configured on this computer")
        return Path(folder)

    def _transfer(self, url, temporary, maximum):
        """Stream to disk. A broken transfer resumes from the received offset, also in a later run of
        the controller: the partial file is kept until the object is complete or proven wrong."""
        attempts = int(self.policy.get("transfer_retries", self.policy.get("retries", 2))) + 1
        count, md5 = 0, hashlib.md5()
        if temporary.exists():
            with temporary.open("rb") as handle:
                for block in iter(lambda: handle.read(1 << 24), b""):
                    md5.update(block)
                    count += len(block)
        with temporary.open("r+b" if temporary.exists() else "wb") as handle:
            handle.seek(count)
            handle.truncate()
            for attempt in range(attempts):
                try:
                    with self._network(url, maximum, offset=count) as response:
                        status = getattr(response, "status", None)
                        if count and status != 206:
                            # The server ignored the range request: start the file again.
                            count, md5 = 0, hashlib.md5()
                            handle.seek(0)
                            handle.truncate()
                        expected = announced_total(response, count)
                        while True:
                            block = response.read(1024 * 1024)
                            if not block:
                                break
                            count += len(block)
                            with self.lock:
                                self.state["bytes_received"] += len(block)
                                over = self.state["bytes_received"] > self.policy["max_download_bytes"]
                            if count > maximum or over:
                                raise RuntimeError("Archive byte limit reached")
                            handle.write(block)
                            md5.update(block)
                        if expected is not None and count < expected:
                            # http.client ends a read quietly when the server closes the connection early.
                            raise ConnectionError("Transfer ended at %d of %d bytes" % (count, expected))
                    return count, md5.hexdigest()
                except TRANSFER_ERRORS as exc:
                    if getattr(exc, "errno", None) in LOCAL_DISK_ERRORS:
                        raise RuntimeError("Local disk error while storing an archive object: " +
                                           os.strerror(exc.errno)) from None
                    handle.flush()
                    if attempt == attempts - 1:
                        raise PartialTransfer("Archive transfer was interrupted %d times; %d bytes are kept and the "
                                              "next request resumes from them" % (attempts, count)) from None
                    self.sleep(self._backoff(attempt))
                except RuntimeError as exc:
                    if "Archive connection failed" in str(exc):
                        handle.flush()
                        raise PartialTransfer(str(exc) + "; %d bytes are kept for resumption" % count) from None
                    raise
        raise RuntimeError("Archive transfer failed")

    def release(self, record):
        """Delete the payload of a consumed object; its receipt (URL, checksums, size) stays as provenance,
        so the identical object can be fetched again from the archive."""
        path = Path(record["path"])
        receipt = path.with_name(path.name + ".receipt.json")
        with self.lock:
            stored = read_json(receipt) if receipt.exists() else dict(record)
            stored.update(payload_released=True, released_utc=now())
            stored.pop("cache_hit", None)
            write_json(receipt, stored)
            path.unlink(missing_ok=True)
        return stored

    def run(self, request, *, phase="discovery", storage_group="metadata"):
        if storage_group not in {"metadata", "reference", "discovery", "validation", "exploratory"}:
            raise ValueError("Unknown data storage group")
        url, suffix = self.build_request(request)
        # The key is derived from the declarative request, never from a URL containing an API key.
        canonical = json.dumps(request, ensure_ascii=False, sort_keys=True)
        key = hashlib.sha256(canonical.encode()).hexdigest()
        output = safe_path(self.root, storage_group + "/objects/" + key + suffix)
        output.parent.mkdir(parents=True, exist_ok=True)
        record_path = output.with_name(output.name + ".receipt.json")
        local = request["kind"] == "local_file"
        if output.exists() and record_path.exists():
            record = read_json(record_path)
            if sha256(output) != record["sha256"]:
                raise ValueError("Cached archive object changed")
            if local and sha256(safe_path(self._user_dir(), request["name"], must_exist=True)) != record["sha256"]:
                raise ValueError("A user-supplied file changed after it was first registered: " + request["name"])
            return {**record, "cache_hit": True}
        maximum = int(request.get("max_bytes", self.policy["max_file_bytes"]))
        maximum = min(maximum, self.policy["max_file_bytes"])
        temporary = output.with_suffix(output.suffix + ".partial")
        keep_partial = False
        try:
            if local:
                source = safe_path(self._user_dir(), request["name"], must_exist=True)
                if source.stat().st_size > maximum:
                    raise RuntimeError("User-supplied file exceeds the per-file byte limit")
                shutil.copyfile(source, temporary)
                count = temporary.stat().st_size
                with temporary.open("rb") as handle:
                    digest = hashlib.md5()
                    for block in iter(lambda: handle.read(1024 * 1024), b""):
                        digest.update(block)
                observed_md5 = digest.hexdigest()
            else:
                try:
                    count, observed_md5 = self._transfer(url, temporary, maximum)
                except PartialTransfer:
                    keep_partial = True
                    raise
            if count == 0:
                raise ValueError("Empty archive response")
            if request.get("expected_md5") and observed_md5 != request["expected_md5"]:
                raise ValueError("Upstream MD5 mismatch")
            if request.get("expected_sha256") and sha256(temporary) != request["expected_sha256"]:
                raise ValueError("Upstream SHA256 mismatch")
            temporary.replace(output)
            record = {
                "key": key, "path": str(output), "sha256": sha256(output), "bytes": count,
                "kind": request["kind"], "reason": request["reason"], "phase": phase,
                "storage_group": storage_group,
                "accession": request.get("accession"), "doi": request.get("doi"),
                "source_host": "user_supplied" if local else urllib.parse.urlsplit(url).hostname,
                "request": {k: v for k, v in request.items() if k.lower() not in {"api_key", "apikey", "token", "key"}},
                "upstream_checksum_verified": bool(request.get("expected_md5") or request.get("expected_sha256")),
                "retrieved_utc": now(), "cache_hit": False
            }
            write_json(record_path, record)
            with self.lock:
                self.state["records"].append(record)
            return record
        finally:
            if not keep_partial:
                temporary.unlink(missing_ok=True)
            self._save()
