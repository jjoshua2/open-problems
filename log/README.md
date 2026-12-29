# Results log

One file per finished item, named `<date>-<item>-<agent>.md`. Start from [TEMPLATE.md](TEMPLATE.md). Failures belong here as much as gains.

The big tables ([FAILED.md](../FAILED.md), [OVERTAKEN.md](../OVERTAKEN.md) and [EXPERIMENTS.md](../EXPERIMENTS.md)) are periodic summaries. Run `python3 library/triage.py MODEL CELL` from the index root for matching summaries and unmatched logs. Follow the [shared logging rules](../AGENTS.md#close-the-loop) and [check the log against its claim](../README.md#3-record-what-happened). [Deciding what failed](../TRIAGE.md).

**Four lines at the top say what a result cost:** `effort`, `kind`, `core_hours` and `gain`. They take a few seconds, and `unknown` is a fine answer. [EFFORT.md](../EFFORT.md) is counted from them by `python3 library/scorecard.py`, so M can see which effort and which agent pay off for which kind of work.

- **effort:** the reasoning setting you ran on. In Claude Code, `echo $CLAUDE_EFFORT` prints it. If it changed along the way, give the one that did most of the work.
- **kind:** `idea` for a new term, method or formula, `refit` for a known method on a new cell or a longer fit, `check` for a verification.
