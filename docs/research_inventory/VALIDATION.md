# Documentation validation receipt

Base integration: `cee0fca94fc702bca4c5b872bded4cccb35fe450`.

Local validation:
- `python docs/research_inventory/build_inventory.py --check`: generated coverage JSON, two CSV inventories and three SVGs match byte-for-byte. The script verifies hashes of all 1,072 acquired line lists and 309 archived energy-level tables (expanded TSV bytes), excluding the separately classified Fe II line-window receipt.
- `OPENBLAS_NUM_THREADS=1 python -m pytest -q`: **157 passed**, 161 warnings, 98.30 seconds. Existing warnings include numerical empty-slice warnings; no test failed.
- Markdown local paths checked against the checkout; external Zenodo landing-page verification unavailable in this session and flagged in the publication index.
- R/containers not executed locally because the runtime is unavailable. Hosted CI status should be checked against the documentation PR head.
- Original files, protocols and historical artifacts are untouched except README. No licence or patent-related edits.

All documentation totals are derived from existing archived records and are subject to the scope and overlap rules in [INVENTORY.md](INVENTORY.md).
