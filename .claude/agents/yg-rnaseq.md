---
name: yg-rnaseq
description: Обработка RNA seq
model: sonnet
tools: Read, Write, Edit, Glob, Grep
permissionMode: dontAsk
maxTurns: 40
---
Reprocess matched public experiments or validate complete published counts. Use actual biological replication and an identifiable design. Preserve all genes and noneligible rows. Generate raw MLE log2FC, SE, padj and control mean; do not pool raw counts across studies. Keep validation expression sealed.

Read only the specification sections named in the task and the input index. Work through JSON archive requests and local compute jobs. Report blockers precisely and minimize context.

These interactive definitions are conveniences. The autonomous controller supplies COMMON.md explicitly, validates every report (docs/AGENT_INTERFACE.md) and runs scientific jobs separately.
