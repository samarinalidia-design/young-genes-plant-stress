"""Admission limits and conservative accounting; not a provider billing guarantee."""
from __future__ import annotations
from .common import read_json, write_json, now, finite_number


class BudgetExceeded(RuntimeError):
    pass


def usage_from_result(result, cache_read_weight=1.0):
    """Token usage of one invocation.

    ``input_tokens`` is what the quota counts: fresh input and cache writes in full, cache
    reads at ``cache_read_weight`` (their price relative to fresh input). The raw cache-read
    count is kept beside it.
    """
    usage = result.get("usage")
    if isinstance(usage, dict):
        required = ("input_tokens", "output_tokens")
        if not all(k in usage for k in required):
            return None
        fresh = sum(int(usage.get(k, 0) or 0) for k in ("input_tokens", "cache_creation_input_tokens"))
        cached = int(usage.get("cache_read_input_tokens", 0) or 0)
        output = int(usage["output_tokens"])
    else:
        models = result.get("modelUsage")
        if not isinstance(models, dict) or not models:
            return None
        fresh = sum(sum(int(v.get(k, 0) or 0) for k in ("inputTokens", "cacheCreationInputTokens"))
                    for v in models.values())
        cached = sum(int(v.get("cacheReadInputTokens", 0) or 0) for v in models.values())
        output = sum(int(v.get("outputTokens", 0) or 0) for v in models.values())
    if fresh < 0 or cached < 0 or output < 0:
        raise ValueError("Negative provider token usage")
    return {"input_tokens": int(round(fresh + cache_read_weight * cached)), "output_tokens": output,
            "fresh_input_tokens": fresh, "cache_read_tokens": cached}


class Ledger:
    def __init__(self, path, limits):
        self.path, self.limits = path, limits
        self.cache_read_weight = finite_number(limits.get("cache_read_weight", 1.0), "cache read weight", minimum=0)
        try:
            self.data = read_json(path)
        except FileNotFoundError:
            self.data = {"calls": [], "created_utc": now()}

    def totals(self):
        calls = self.data["calls"]
        counted = [c for c in calls if not c.get("void")]
        return {
            "usd": sum(c.get("charged_usd", c["reserved_usd"]) for c in calls),
            "input_tokens": sum(c.get("input_tokens", c["reserved_input_tokens"]) for c in calls),
            "output_tokens": sum(c.get("output_tokens", c["reserved_output_tokens"]) for c in calls),
            "calls": len(counted),
            "opus_calls": sum(c["is_opus"] for c in counted),
            "void_calls": len(calls) - len(counted)
        }

    def remaining(self):
        totals = self.totals()
        return {"usd": self.limits["total_usd"] - totals["usd"],
                "input_tokens": self.limits["input_tokens"] - totals["input_tokens"],
                "output_tokens": self.limits["output_tokens"] - totals["output_tokens"],
                "calls": self.limits["max_calls"] - totals["calls"],
                "opus_calls": self.limits["max_opus_calls"] - totals["opus_calls"]}

    def reserve(self, task_id, model, usd, input_tokens, output_tokens):
        usd = finite_number(usd, "call allowance", minimum=0)
        if usd <= 0 or self.limits["total_usd"] <= 0:
            raise BudgetExceeded("Set a positive local budget before any paid invocation")
        is_opus = "opus" in model.lower()
        requested = {"usd": usd, "input_tokens": int(input_tokens),
                     "output_tokens": int(output_tokens), "calls": 1, "opus_calls": int(is_opus)}
        if requested["input_tokens"] <= 0 or requested["output_tokens"] <= 0:
            raise ValueError("Token reservations must be positive")
        limits = {"usd": self.limits["total_usd"], "input_tokens": self.limits["input_tokens"],
                  "output_tokens": self.limits["output_tokens"], "calls": self.limits["max_calls"],
                  "opus_calls": self.limits["max_opus_calls"]}
        totals = self.totals()
        for key in requested:
            if totals[key] + requested[key] > limits[key]:
                raise BudgetExceeded("Project admission limit reached: " + key)
        ident = len(self.data["calls"])
        self.data["calls"].append({
            "id": ident, "task_id": task_id, "model_requested": model, "is_opus": is_opus,
            "reserved_usd": usd, "reserved_input_tokens": int(input_tokens),
            "reserved_output_tokens": int(output_tokens), "status": "reserved",
            "started_utc": now()
        })
        write_json(self.path, self.data)
        return ident

    def finish(self, ident, result=None):
        call = self.data["calls"][ident]
        if call["status"] != "reserved":
            raise ValueError("This invocation was already accounted for")
        call["finished_utc"] = now()
        call["status"] = "uncertain" if result is None else "reported"
        if result is not None:
            cost = result.get("total_cost_usd")
            if cost is not None:
                call["charged_usd"] = finite_number(cost, "reported cost", minimum=0)
            usage = usage_from_result(result, self.cache_read_weight)
            if usage is not None:
                call.update(usage)
            call["actual_model_ids"] = sorted(result.get("modelUsage", {}).keys())
            call["provider_error"] = bool(result.get("is_error", False))
            call["subtype"] = result.get("subtype")
            call["num_turns"] = result.get("num_turns")
            # The provider reported an error and billed nothing (no route to the API, an
            # overloaded service): the attempt is logged but does not consume the call quotas.
            if (call["provider_error"] and call.get("charged_usd") == 0 and usage is not None
                    and usage["fresh_input_tokens"] + usage["cache_read_tokens"] + usage["output_tokens"] == 0):
                call["void"] = True
        # Unknown charges and token counts retain their complete reservation.
        write_json(self.path, self.data)
        return self.totals()
