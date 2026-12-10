# Commands
- Init submodule (syng): `git submodule update --init`
- Build: `cmake -S . -B build && cmake --build build -j`
- C++ tests (doctest): `ctest --test-dir build --output-on-failure` (binary: `build/tests/unit_tests`)
- Python tests: `cd scripts && python3 test_generate_syncmer_paf.py`
- ONEview (needed to inspect or edit fixtures): `make ONEview` in `external/syng`

# Workflow
- Feature specs live in `.ai/specs/<command>-specs.md`. When implementing one, follow its Tasks in
  order and run each task's Verify step. If the spec and this file conflict, the spec wins.
- After implementing a spec, use the `reviewer` agent to check the diff against it.

# Conventions for new commands
- CLI wrapper in `src/commands.cpp` (argc check, usage string, `check_open_file` before any work);
  dispatch branch and usage banner in `src/main.cpp`; core logic in `src/syncmerstats.cpp`.
- Reuse the ONElib P/I/z/o parsing idioms from `compute_syncmer_distances_from_paths`.
- No new external dependencies. Never change the output format of existing commands.
- Every command needs tests in `tests/test_syncmerstats.cpp` (core function) and
  `tests/test_commands.cpp` (CLI wrapper), and a section in `README.md` (Usage block + Commands).

# Gotchas
- `.1path` files may lack `I` lines (graph built with `syng -noNames`): fall back to the 1-based
  sequence number in file from the `P` line.
- `z`-line syncmer IDs are signed (negative = traversed in reverse); keep the sign in output.
- Test fixtures in `tests/data/` are hand-edited binaries: follow the ONEview round-trip in
  `tests/data/README.md`, and document every new fixture in its table.
