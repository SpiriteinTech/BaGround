# Replaying a published prompt

The numerical replication uses frozen predictions. Use this optional example to ask a current model a binding question from POISK, AbGround or [Figure 7](traces.md). A new answer may differ from the recorded answer. The examples below describe interfaces for new calls and make no assumptions about a historical model's availability or routing.

Start at the repository root. Choose a case and mode from [the prompt file](../traces/prompts.jsonl). Set `MODEL_ID` to an API model identifier from your account. Display names in the paper are labels for the archived experiments.

```bash
python -m baground.infer --provider openai --model "$MODEL_ID" --case P14C04 --mode direct
python -m baground.infer --provider openai --model "$MODEL_ID" --case P14C04 --mode explain
```

To reconstruct a direct binding question, select an `input_id` in [POISK](../data/poisk/sequences.csv.gz) or a `sample_id` in [AbGround](../data/abground/sequences.csv). A unique prefix is sufficient. Each command renders one sequence pair without passing the label or measured affinity to the model.

```bash
python -m baground.infer --provider anthropic --model "$MODEL_ID" --dataset poisk --case 0003361a --wording P1
python -m baground.infer --provider google --model "$MODEL_ID" --dataset abground --case a95fa6e4 --wording P2
```

Use P1 for the 50-candidate POISK lists. The other binding comparisons use P1, P2 and P3. Each wording is a separate input. The templates and examples cover language models. Folding model comparisons use the archived structural scores.

These commands print the request bodies locally. Switch `--provider` and the model ID together to select a different interface.

| Provider | Native request format | Environment variable for live use |
| --- | --- | --- |
| OpenAI | [Chat Completions](https://platform.openai.com/docs/api-reference/chat/create) | `OPENAI_API_KEY` |
| Anthropic | [Messages](https://platform.claude.com/docs/en/api/messages/create) | `ANTHROPIC_API_KEY` |
| Google | [GenerateContent](https://ai.google.dev/api/generate-content) | `GEMINI_API_KEY` |

Add `--send` only to submit one billable request using the corresponding environment variable. The script returns the final answer and prompt identifier as one JSON line. Set `--max-tokens` to adjust the output budget. No tools are supplied. To use another provider, the archived `messages` arrays give the system and user messages in chat format. Keep both texts unchanged for a direct comparison.

Store new outputs separately from the paper results, for example in the ignored `live/` directory.
