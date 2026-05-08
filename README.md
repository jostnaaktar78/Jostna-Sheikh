# Coronavirus Genome Project

This workspace contains a runnable Python script for comparing sample genome
sequences against a coronavirus reference genome.

## Run

```bash
python3 /Users/sumayaaktar/Documents/Codex/2026-04-18-files-mentioned-by-the-user-coronavirus/analyze_coronavirus.py
```

You can also pass a custom reference and custom sample files:

```bash
python3 /Users/sumayaaktar/Documents/Codex/2026-04-18-files-mentioned-by-the-user-coronavirus/analyze_coronavirus.py \
  /path/to/reference.txt \
  /path/to/sample1.txt \
  /path/to/sample2.txt
```

## What it does

- Cleans each file to keep only `A`, `C`, `G`, `T`, and `N`
- Finds the most likely alignment offset against the reference
- Reports match counts, mutation counts, unknown bases, and coverage
- Flags low-confidence or non-matching sequences
