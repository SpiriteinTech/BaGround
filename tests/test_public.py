"""Small invariant tests independent of the paper's numerical results."""
import json
import unittest

from baground.infer import ROOT, binding_prompt, final_text, request_body
from baground.probes import chance


class Metrics(unittest.TestCase):
    def test_overlap(self):
        self.assertEqual(chance(100, 10, 0), 0)
        self.assertAlmostEqual(chance(100, 10, 1), 0.1)
        self.assertAlmostEqual(chance(5, 2, 2), 0.7)
        self.assertEqual(chance(20, 1, 20), 1)
        with self.assertRaises(ValueError):
            chance(100, 10, 21)


class NativeRequests(unittest.TestCase):
    def test_prompt_contents(self):
        prompts = (ROOT / "traces/prompts.jsonl").read_text(encoding="utf-8").splitlines()
        self.assertTrue(prompts)
        for prompt in map(json.loads, prompts):
            messages = prompt["messages"]
            system, user = [m["content"] for m in messages]
            for provider in ("anthropic", "openai", "google"):
                url, body = request_body(provider, "example", messages, 512)
                self.assertTrue(url.startswith("https://"))
                self.assertNotIn("tools", body)
                encoded = json.dumps(body)
                for content in [system, user]:
                    self.assertIn(json.dumps(content), encoded)

    def test_dataset_templates(self):
        for cohort, case in [("poisk", "0003361a"), ("abground", "a95fa6e4")]:
            prompts = [binding_prompt(cohort, case, key) for key in ("P1", "P2", "P3")]
            self.assertEqual(len({p["sha256"] for p in prompts}), 3)
            for p in prompts:
                self.assertNotIn(" sequence]", p["messages"][-1]["content"])
                self.assertNotIn(p["case"], p["messages"][-1]["content"])
        records = (ROOT / "traces/prompts.jsonl").read_text(encoding="utf-8").splitlines()
        original = next(p for p in map(json.loads, records)
                        if p["case"] == "PD-L1 nonbinder" and p["mode"] == "direct")
        self.assertEqual(binding_prompt("abground", "a95fa6e4", "P1")["sha256"],
                         original["sha256"])

    def test_response_extraction(self):
        cases = {"openai": {"choices": [{"message": {"content": "ok"}}]},
                 "anthropic": {"content": [{"type": "text", "text": "ok"}]},
                 "google": {"candidates": [{"content": {"parts": [{"text": "ok"}]}}]}}
        for provider, response in cases.items():
            self.assertEqual(final_text(provider, response), "ok")


if __name__ == "__main__":
    unittest.main()
