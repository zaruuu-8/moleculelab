.PHONY: help setup fetch curate train verify bundle test test-py test-ui api dev build preview all clean audit

PY := uv run
APP := app

help:
	@echo "MoleculeLab — reproducible EGFR QSAR workbench"
	@echo ""
	@echo "  make setup    Create the locked Python env and install frontend deps"
	@echo "  make fetch    Download ChEMBL snapshots (writes data/raw/, records SHA-256)"
	@echo "  make curate   Curate, standardize, aggregate, freeze the splits"
	@echo "  make train    Grouped-CV selection, fit, evaluate once on the test split"
	@echo "  make verify   Independent re-audit of rows and metrics (needs network)"
	@echo "  make bundle   Publish JSON bundles for the dashboard"
	@echo "  make test     Full Python test suite + frontend typecheck"
	@echo "  make api      Serve the live prediction API on :8000"
	@echo "  make dev      Serve the dashboard on :5173"
	@echo "  make build    Production frontend build"
	@echo "  make all      fetch -> curate -> train -> verify -> bundle -> test"
	@echo ""
	@echo "Clean-clone walkthrough: make setup && make all && make dev"

setup:
	uv sync
	cd $(APP) && npm install
	@echo ""
	@echo "Environment ready. Next: make fetch"

fetch:
	$(PY) python scripts/fetch.py

refetch:
	$(PY) python scripts/fetch.py --force

curate:
	$(PY) python scripts/curate_dataset.py

train:
	$(PY) python scripts/train.py

verify:
	$(PY) python scripts/verify.py

verify-offline:
	$(PY) python scripts/verify.py --no-network

bundle:
	$(PY) python scripts/bundle.py

test: test-py test-ui

test-py:
	$(PY) pytest tests/ -v

test-ui:
	cd $(APP) && npx tsc -b --noEmit

api:
	$(PY) uvicorn api.main:app --host 127.0.0.1 --port 8000 --reload

dev:
	cd $(APP) && npm run dev

build:
	cd $(APP) && npm run build

preview:
	cd $(APP) && npm run preview

all: fetch curate train verify bundle test
	@echo ""
	@echo "Pipeline complete. Run 'make dev' (and 'make api' in another shell) to view."

clean:
	rm -rf $(APP)/dist $(APP)/node_modules/.tmp
	find . -type d -name __pycache__ -prune -exec rm -rf {} +
	find . -type d -name .pytest_cache -prune -exec rm -rf {} +
	@echo "Removed build output and caches. Raw data and artifacts were kept."
