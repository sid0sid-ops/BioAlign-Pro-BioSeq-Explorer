# Contributing to BioSeq Explorer

Thanks for your interest in improving **BioSeq Explorer (BioAlign-Pro)**! Every bug report, scientific calculation review, and pull request is welcome.

## Development Setup

### Option A: Docker (Recommended)
```bash
git clone https://github.com/sid0sid-ops/BioAlign-Pro-BioSeq-Explorer.git
cd BioAlign-Pro-BioSeq-Explorer
docker compose up -d --build
```
The workstation will be available at `http://localhost:3838`.

### Option B: Local R
1. Install R 4.4+ (tested on R 4.6.2) and system build tools (`xcode-select --install` on macOS, Rtools on Windows, or `libcurl`/`libssl`/`libxml2`/`libuv1` headers on Linux).
2. Run:
   ```r
   source("bootstrap.R")
   ```

## Running Tests

Before opening a pull request, run the automated verification suite (works in base R with no Shiny/Bioconductor install required):

```bash
Rscript tests/test_calculations.R
```

If running inside Docker, you can also run the Shiny `testServer` + Bioconductor motif suite:

```bash
docker compose exec bioseq-explorer Rscript scratch/verify_tests.R
```

## Pull Request Workflow

1. Fork the repository or create a feature branch from `main`:
   ```bash
   git checkout -b fix/your-short-description
   ```
2. Keep changes focused and modular. Adding a new tool only requires:
   - A directory under `tools/<tool_name>/` (`ui.R`, `server.R`, `helpers.R`)
   - An entry in `tools/registry.R`
   - Sourcing the tool files in `global.R`
3. Ensure all GitHub Actions CI checks pass on your PR:
   - **R Syntax & Calculation Tests** (`tests/test_calculations.R`)
   - **Repository Hygiene Check**
   - **Docker Image Build Check**
4. Open a Pull Request describing what changed, why, and how you tested it.

## Scientific Accuracy Guidelines

Bioinformatics tools live or die by mathematical correctness. When adding or modifying calculations:
- Cite standard formulas (e.g., Wright 1990 for ENC, Needleman-Wunsch for global alignment).
- Add regression tests to `tests/test_calculations.R` with independently verified expected values.
- Clearly label any heuristic/approximate reference profiles vs. curated database tables.
- Never fabricate fallback annotations when an external database is offline.

## License

By contributing, you agree that your contributions will be licensed under the [MIT License](LICENSE).
