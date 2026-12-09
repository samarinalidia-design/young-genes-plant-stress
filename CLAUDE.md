# Young gene stress response project

The authoritative scientific specification is docs/TECHNICAL_SPEC_RU.md (version 1.1); docs/spec/ holds the same text split by section.
The exact interface between the roles and the controller is docs/AGENT_INTERFACE.md.
Run the deterministic controller, not an unrestricted Claude session over runtime.
Launch order: setup.sh, build_images.py, doctor --check-images (free), start.sh smoke (one small call), start.sh --mode pilot, --mode pre, approve-freeze, --mode all.
The study uses existing public experiments and targets New Phytologist (until 2026-12-09: Nature Plants), traditional subscription route without author charges.
No author data, funding or scientific results may be invented.
The runtime/control directory, frozen inputs and validation expression are controlled by the host program.
Interactive .claude/agents files do not provide the isolation of the autonomous runner; regenerate them with scripts/sync_agents.py.
Scientific workers write job descriptions; separate containers execute them without API keys or a network.
Roles authenticate with an Anthropic API key or with a Claude subscription token (claude_cli.auth in project.local.json, set by scripts/configure.py --auth); neither secret is ever written inside the project, runtime or an image. By the owner's decision of 2026-11-29 the secret may be kept in a per-user file outside the project (~/.config/ygstress/, mode 600, created by a person with scripts/save_secret.sh); start.sh reads it from there, and Claude must never read, print or copy that file.
A person sends an accepted task back with python -m ygstress reopen --task ID --reason "..."; nobody edits runtime/control by hand.
After editing the specification run scripts/split_spec.py and scripts/build_spec_docx.py; after editing prompts or roles run scripts/sync_agents.py; then python -m unittest discover -s tests.
