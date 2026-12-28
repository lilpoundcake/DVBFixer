# DVBFixer agent entry point

Read [AGENTS.md](AGENTS.md) first. It owns repository rules, scientific
invariants, environment constraints and verification. For GUI work also read
[gui/CLAUDE.md](gui/CLAUDE.md).

Use the [agent map](docs/agent/README.md) to find the task, context,
contracts, invariants, change group and focused checks. Verify them against
current code and tests, report contradictions and keep one coordinating owner
per `exclusive-owner` group. Historical plans and experiments do not establish
shipped capabilities. After focused verification run
`python scripts/check_agent_docs.py` and `git diff --check`.
