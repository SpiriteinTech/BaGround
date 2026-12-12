"""Format or submit a single benchmark prompt with a native API."""
import argparse
import csv
import gzip
import hashlib
import json
import os
import re
from pathlib import Path
from urllib.request import HTTPRedirectHandler, Request, build_opener

ROOT = Path(__file__).resolve().parents[1]
KEYS = {"openai": "OPENAI_API_KEY", "anthropic": "ANTHROPIC_API_KEY",
        "google": "GEMINI_API_KEY"}


class NoRedirect(HTTPRedirectHandler):
    def redirect_request(self, *args, **kwargs):
        return None


def binding_prompt(dataset, case, wording):
    """Fill one paper scoring template using a unique case ID or its prefix."""
    folder = ROOT / "data" / dataset
    if dataset == "poisk":
        handle = gzip.open(folder / "sequences.csv.gz", "rt", encoding="utf-8", newline="")
        identifier = "input_id"
        fields = {"antigen": "antigen", "VH": "vh", "VL": "vl"}
    else:
        handle = (folder / "sequences.csv").open(encoding="utf-8", newline="")
        identifier = "sample_id"
        fields = {"antigen": "antigen_sequence", "VHH": "vhh_sequence"}
    with handle:
        rows = [r for r in csv.DictReader(handle) if r[identifier].startswith(case)]
    if len(rows) != 1:
        raise ValueError(f"Expected one matching {identifier}, found {len(rows)}.")
    row = rows[0]
    messages = json.loads((folder / "prompts.json").read_text(encoding="utf-8"))[wording]
    for label, field in fields.items():
        token = f"[{label} sequence]"
        if token not in messages[-1]["content"] or not row[field]:
            raise ValueError(f"Missing sequence or placeholder for {field}")
        messages[-1]["content"] = messages[-1]["content"].replace(token, row[field])
    content = json.dumps(messages, ensure_ascii=False, sort_keys=True, separators=(",", ":"))
    return {"case": row[identifier], "messages": messages,
            "sha256": hashlib.sha256(content.encode()).hexdigest()}


def request_body(provider, model, messages, max_tokens):
    if not re.fullmatch(r"[A-Za-z0-9_.:-]+", model):
        raise ValueError("Pass a model ID from the selected provider.")
    system = "\n".join(m["content"] for m in messages if m["role"] == "system")
    users = [m for m in messages if m["role"] == "user"]
    if len(users) != 1 or not system or max_tokens < 1:
        raise ValueError("Expected one user message, system instructions and a positive token limit.")
    if provider == "openai":
        return "https://api.openai.com/v1/chat/completions", {
            "model": model, "messages": messages, "max_completion_tokens": max_tokens}
    if provider == "anthropic":
        return "https://api.anthropic.com/v1/messages", {
            "model": model, "system": system, "messages": users, "max_tokens": max_tokens}
    if provider == "google":
        url = f"https://generativelanguage.googleapis.com/v1beta/models/{model}:generateContent"
        return url, {"systemInstruction": {"parts": [{"text": system}]},
                     "contents": [{"role": "user", "parts": [{"text": users[0]["content"]}]}],
                     "generationConfig": {"maxOutputTokens": max_tokens}}
    raise ValueError(provider)


def final_text(provider, response):
    if provider == "openai":
        text = response["choices"][0]["message"]["content"]
    elif provider == "anthropic":
        text = "".join(p["text"] for p in response["content"] if p["type"] == "text")
    else:
        parts = response["candidates"][0]["content"]["parts"]
        text = "".join(p.get("text", "") for p in parts if not p.get("thought"))
    if not text or not text.strip():
        raise ValueError("The API returned no answer text.")
    return text


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--provider", choices=KEYS, required=True)
    parser.add_argument("--model", required=True)
    parser.add_argument("--dataset", choices=("traces", "poisk", "abground"), default="traces")
    parser.add_argument("--wording", choices=("P1", "P2", "P3"))
    parser.add_argument("--case", default="P14C04")
    parser.add_argument("--mode", choices=["direct", "explain"], default="direct")
    parser.add_argument("--max-tokens", type=int, default=4096)
    parser.add_argument("--send", action="store_true", help="Make one billable API request.")
    args = parser.parse_args()
    if args.dataset == "traces":
        if args.wording:
            parser.error("--wording applies to the POISK and AbGround datasets.")
        prompts = (ROOT / "traces/prompts.jsonl").read_text(encoding="utf-8").splitlines()
        matches = [p for p in map(json.loads, prompts)
                   if (p["case"], p["mode"]) == (args.case, args.mode)]
        if len(matches) != 1:
            parser.error("Select a case and mode from traces/prompts.jsonl.")
        prompt = matches[0]
    else:
        if args.mode == "explain":
            parser.error("Use the traces dataset for explanation prompts.")
        try:
            prompt = binding_prompt(args.dataset, args.case, args.wording or "P1")
        except ValueError as exc:
            parser.error(str(exc))
    url, body = request_body(args.provider, args.model, prompt["messages"], args.max_tokens)
    if not args.send:
        print(json.dumps({"url": url, "body": body}, indent=2, ensure_ascii=False))
        return
    key = os.environ.get(KEYS[args.provider])
    if not key:
        parser.error(f"Set {KEYS[args.provider]} before using --send.")
    auth = {"openai": {"Authorization": f"Bearer {key}"},
            "google": {"x-goog-api-key": key},
            "anthropic": {"x-api-key": key, "anthropic-version": "2023-06-01"}}
    req = Request(url, data=json.dumps(body).encode(),
                  headers={"Content-Type": "application/json", **auth[args.provider]})
    with build_opener(NoRedirect()).open(req, timeout=300) as stream:
        answer = final_text(args.provider, json.load(stream))
    print(json.dumps({"provider": args.provider, "model": args.model,
                      "dataset": args.dataset, "case": prompt["case"], "mode": args.mode,
                      "wording": (args.wording or "P1") if args.dataset != "traces" else None,
                      "prompt_sha256": prompt["sha256"],
                      "answer_text": answer}, ensure_ascii=False))


if __name__ == "__main__":
    main()
