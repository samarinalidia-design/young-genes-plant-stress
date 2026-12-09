"""Pairwise divergence times from a published dated seed-plant tree (Smith & Brown 2018, big_seed_plant_trees, downloaded
through the controller). Newick parsed locally; ultrametric: age(MRCA)=tree_height-depth(MRCA).
Writes qc/dated_divergence.tsv and qc/dated_tree_summary.json. Never fails the call: status is recorded in the summary.
Usage: dated_tree.py --out /work"""
import argparse, hashlib, json, os, re, sys, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import divergence_table
ap = argparse.ArgumentParser(); ap.add_argument("--out", default="/work"); a = ap.parse_args()
os.makedirs(f"{a.out}/qc", exist_ok=True)
summ = {"status": "no_tree_available", "candidates": []}
try:
    man = json.load(open("/work/dataset_manifest.json"))
    cands = [e for e in man if "big_seed_plant_trees" in str((e.get("request") or {}).get("url", "")) and e.get("dataset_path")]
    summ["candidates"] = [{"url": e["request"]["url"], "sha256": e.get("sha256"), "bytes": e.get("bytes")} for e in cands]
    trees = [e for e in cands if e["request"]["url"].endswith(".tre")]
    # prefer ALLMB (taxonomy-complete) then GBMB
    trees.sort(key=lambda e: (0 if "ALLMB" in e["request"]["url"] else 1))
    if not trees:
        raise RuntimeError("no .tre object in dataset manifest")
    e = trees[0]; txt = open(e["dataset_path"], errors="replace").read().strip()
    parent, name, bl, has_child = [-1], [""], [0.0], [False]; cur = 0
    for m in re.finditer(r"\(|\)|,|;|:[^(),;]*|[^(),;:]+", txt):
        t = m.group()
        if t == "(":
            parent.append(cur); name.append(""); bl.append(0.0); has_child.append(False); has_child[cur] = True; cur = len(parent) - 1
        elif t == ",":
            cur = parent[cur]; parent.append(cur); name.append(""); bl.append(0.0); has_child.append(False); has_child[cur] = True; cur = len(parent) - 1
        elif t == ")":
            cur = parent[cur]
        elif t == ";":
            break
        elif t.startswith(":"):
            try: bl[cur] = float(t[1:])
            except ValueError: pass
        else:
            name[cur] = t.strip("'\" ")
    n = len(parent); depth = [0.0] * n
    for i in range(1, n): depth[i] = depth[parent[i]] + bl[i]
    tips = [i for i in range(n) if not has_child[i] and name[i]]
    H = max(depth[i] for i in tips)
    spread = max(depth[i] for i in tips) - min(depth[i] for i in tips)
    tip_by = {name[i]: i for i in tips}; genus = {}
    for nm, i in tip_by.items(): genus.setdefault(nm.split("_")[0], i)
    sps = json.load(open("/previous/ref/panel_species.json")); D = divergence_table()
    need = sorted(set(sps) | {x for x, _ in D})
    res, proxy = {}, {}
    for s in need:
        if s in tip_by: res[s] = tip_by[s]; proxy[s] = "exact"
        elif s.split("_")[0] in genus: res[s] = genus[s.split("_")[0]]; proxy[s] = "genus_proxy"
    path = {}
    for s, i in res.items():
        p = []; j = i
        while j != -1: p.append(j); j = parent[j]
        path[s] = p
    rows = []; disc = 0; ratios = []
    names = sorted(res)
    for x in range(len(names)):
        for y in range(x + 1, len(names)):
            A, B = names[x], names[y]
            if res[A] == res[B]: continue
            sb = set(path[B]); mrca = next(j for j in path[A] if j in sb)
            age = H - depth[mrca]; cons = D.get((A, B))
            rows.append((A, B, round(age, 3), cons if cons is not None else "NA", proxy[A], proxy[B]))
            if cons:
                ratios.append(age / cons)
                if (age > 70) != (cons > 70): disc += 1
    with open(f"{a.out}/qc/dated_divergence.tsv", "w") as f:
        f.write("sp_a\tsp_b\tdated_Ma\tconsensus_Ma\tproxy_a\tproxy_b\n")
        for r in rows: f.write("\t".join(map(str, r)) + "\n")
    ratios.sort()
    summ.update({"status": "ok", "source_url": e["request"]["url"], "sha256": e["sha256"], "bytes": e["bytes"], "n_tips": len(tips),
                 "tree_height_Ma": round(H, 2), "ultrametric_spread": round(spread, 4), "n_species_resolved": len(res),
                 "n_exact": sum(v == "exact" for v in proxy.values()), "n_genus_proxy": sum(v == "genus_proxy" for v in proxy.values()),
                 "unresolved_species": sorted(set(need) - set(res)), "n_pairs": len(rows),
                 "pairs_discordant_vs_consensus_at_70Ma": disc,
                 "dated_over_consensus_ratio_quantiles": [round(ratios[int(q * (len(ratios) - 1))], 3) for q in (0.05, .25, .5, .75, .95)] if ratios else None})
except Exception as ex:
    summ["error"] = f"{type(ex).__name__}: {ex}"
json.dump(summ, open(f"{a.out}/qc/dated_tree_summary.json", "w"), indent=1)
print(json.dumps({k: v for k, v in summ.items() if k != "candidates"})[:800], file=sys.stderr)
