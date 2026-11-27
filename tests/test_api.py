"""API tests: valid, invalid, oversize, unavailable, deterministic, bounded.

Required by BRIEF.md section 5. These exercise the real app through
TestClient; they are skipped only if no trained model artifact exists.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from api.main import app, load_model  # noqa: E402
from moleculelab import config  # noqa: E402

GEFITINIB = "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1"
ASPIRIN = "CC(=O)Oc1ccccc1C(=O)O"


@pytest.fixture(scope="module")
def client():
    load_model()
    import api.main as api_module

    if api_module.MODEL is None:
        pytest.skip(f"no trained model available: {api_module.MODEL_LOAD_ERROR}")
    # Rate limiting is per-window and global to the process; clear it so test
    # ordering cannot make an unrelated assertion fail.
    api_module._REQUEST_LOG.clear()
    api_module._CACHE.clear()
    with TestClient(app) as test_client:
        yield test_client
    api_module._REQUEST_LOG.clear()


@pytest.fixture(autouse=True)
def _reset_rate_limit():
    import api.main as api_module

    api_module._REQUEST_LOG.clear()
    yield


# ==========================================================================
# Health
# ==========================================================================


def test_health_reports_a_run_id(client):
    """The UI matches this run_id against the bundle's to detect a mismatch."""
    response = client.get("/api/health")
    assert response.status_code == 200
    body = response.json()
    assert body["status"] == "ok"
    assert body["run_id"]
    assert body["n_training_reference"] > 0


def test_health_states_the_conformal_assumption(client):
    body = client.get("/api/health").json()
    assert "exchangeab" in body["conformal"]["assumption"].lower()


def test_health_publishes_input_bounds(client):
    bounds = client.get("/api/health").json()["bounds"]
    assert bounds["max_smiles_length"] == config.MAX_SMILES_LENGTH
    assert bounds["max_heavy_atoms"] == config.MAX_HEAVY_ATOMS


# ==========================================================================
# Valid prediction
# ==========================================================================


def test_predict_valid_molecule(client):
    response = client.post("/api/predict", json={"smiles": GEFITINIB})
    assert response.status_code == 200
    body = response.json()
    assert config.PIC50_MIN <= body["prediction"]["pic50"] <= config.PIC50_MAX
    assert body["prediction"]["indicative_ic50_nm"] > 0
    assert body["standardized_smiles"]
    assert body["svg"].startswith("<svg") or body["svg"].startswith("<?xml")


def test_predict_returns_nearest_analogs_with_real_values(client):
    body = client.post("/api/predict", json={"smiles": GEFITINIB}).json()
    analogs = body["applicability_domain"]["nearest_analogs"]
    assert analogs
    sims = [a["tanimoto"] for a in analogs]
    assert sims == sorted(sims, reverse=True)
    for analog in analogs:
        assert analog["molecule_chembl_id"]
        assert analog["chembl_url"].startswith("https://www.ebi.ac.uk/chembl/")
        assert 0 <= analog["measured_pic50"] <= 14


def test_predict_reports_novelty_and_domain_status(client):
    body = client.post("/api/predict", json={"smiles": GEFITINIB}).json()
    domain = body["applicability_domain"]
    assert 0.0 <= domain["max_tanimoto"] <= 1.0
    assert domain["novelty_bin"] in {label for _, _, label in config.NOVELTY_BINS}
    assert isinstance(domain["in_domain"], bool)


def test_predict_includes_interval_with_its_assumption(client):
    prediction = client.post("/api/predict", json={"smiles": GEFITINIB}).json()["prediction"]
    assert prediction["interval_low_pic50"] < prediction["pic50"] < prediction["interval_high_pic50"]
    assert "exchangeab" in prediction["interval_note"].lower()


def test_predict_flags_an_out_of_domain_molecule(client):
    """A molecule unlike the training chemistry must be warned about."""
    body = client.post("/api/predict", json={"smiles": "CCCCCCCCCCCCCCCCCC"}).json()
    domain = body["applicability_domain"]
    assert domain["in_domain"] is False
    assert any("OUT OF DOMAIN" in w for w in domain["warnings"])


def test_predict_includes_descriptors_with_units(client):
    body = client.post("/api/predict", json={"smiles": ASPIRIN}).json()
    assert set(body["descriptors"]) == set(config.DESCRIPTOR_SPEC)
    assert set(body["descriptor_units"]) == set(config.DESCRIPTOR_SPEC)
    assert body["descriptors"]["mol_weight"] == pytest.approx(180.159, abs=0.01)


def test_predict_fingerprint_block_disclaims_causality(client):
    body = client.post("/api/predict", json={"smiles": ASPIRIN}).json()
    fingerprint = body["fingerprint"]
    assert fingerprint["n_bits_total"] == config.MORGAN_NBITS
    assert 0 < fingerprint["n_bits_set"] < config.MORGAN_NBITS
    assert "mechanistic" in fingerprint["note"].lower()


def test_predict_carries_a_disclaimer(client):
    body = client.post("/api/predict", json={"smiles": ASPIRIN}).json()
    assert "not" in body["disclaimer"].lower()
    assert "efficacy" in body["disclaimer"].lower()


# ==========================================================================
# Determinism
# ==========================================================================


def test_identical_smiles_gives_identical_prediction(client):
    """The guarantee stated in the model card."""
    first = client.post("/api/predict", json={"smiles": GEFITINIB}).json()
    import api.main as api_module

    api_module._CACHE.clear()  # force a genuine recomputation
    second = client.post("/api/predict", json={"smiles": GEFITINIB}).json()
    assert abs(first["prediction"]["pic50"] - second["prediction"]["pic50"]) <= (
        config.DETERMINISM_TOLERANCE + 1e-4  # export rounding
    )


def test_equivalent_smiles_spellings_give_the_same_prediction(client):
    """Standardization must make representation irrelevant."""
    import api.main as api_module

    api_module._CACHE.clear()
    a = client.post("/api/predict", json={"smiles": "c1ccccc1O"}).json()
    api_module._CACHE.clear()
    b = client.post("/api/predict", json={"smiles": "Oc1ccccc1"}).json()
    assert a["standardized_smiles"] == b["standardized_smiles"]
    assert a["prediction"]["pic50"] == pytest.approx(b["prediction"]["pic50"])


def test_salt_form_matches_free_base(client):
    import api.main as api_module

    api_module._CACHE.clear()
    base = client.post("/api/predict", json={"smiles": "CCNc1ccccc1"}).json()
    api_module._CACHE.clear()
    salt = client.post("/api/predict", json={"smiles": "CCNc1ccccc1.Cl"}).json()
    assert base["standardized_smiles"] == salt["standardized_smiles"]
    assert salt["standardization"]["salt_or_counterion_removed"] is True


def test_cache_is_reported_honestly(client):
    import api.main as api_module

    api_module._CACHE.clear()
    first = client.post("/api/predict", json={"smiles": ASPIRIN}).json()
    second = client.post("/api/predict", json={"smiles": ASPIRIN}).json()
    assert first["cached"] is False
    assert second["cached"] is True


# ==========================================================================
# Invalid input
# ==========================================================================


@pytest.mark.parametrize(
    "bad_smiles",
    ["not_a_molecule", "C(C(C", "c1ccccc", "[Xx]", "!!!!", "C1=CC=CC=C"],
)
def test_predict_rejects_unparseable_smiles(client, bad_smiles):
    response = client.post("/api/predict", json={"smiles": bad_smiles})
    assert response.status_code == 422
    body = response.json()
    assert body["kind"] == "input"
    assert body["detail"]
    assert "Traceback" not in str(body)


def test_predict_rejects_unsupported_element_and_names_it(client):
    response = client.post("/api/predict", json={"smiles": "c1ccccc1[Hg]Cl"})
    assert response.status_code == 422
    body = response.json()
    assert "Hg" in body["detail"]
    assert "allowed_elements" in body


def test_predict_rejects_oversize_smiles(client):
    """Pydantic bounds the length before any chemistry is attempted."""
    response = client.post(
        "/api/predict", json={"smiles": "C" * (config.MAX_SMILES_LENGTH + 50)}
    )
    assert response.status_code == 422


def test_predict_rejects_too_many_heavy_atoms(client):
    """Inside the length limit but beyond the atom-count limit."""
    huge = "C" * (config.MAX_HEAVY_ATOMS + 10)
    assert len(huge) <= config.MAX_SMILES_LENGTH
    response = client.post("/api/predict", json={"smiles": huge})
    assert response.status_code == 422
    assert "heavy atom" in response.json()["detail"].lower()


def test_predict_rejects_blank_and_whitespace(client):
    assert client.post("/api/predict", json={"smiles": ""}).status_code == 422
    assert client.post("/api/predict", json={"smiles": "   "}).status_code == 422


def test_predict_rejects_control_characters(client):
    response = client.post("/api/predict", json={"smiles": "CCO\x00CC"})
    assert response.status_code == 422


def test_predict_rejects_missing_field(client):
    assert client.post("/api/predict", json={}).status_code == 422


def test_predict_rejects_wrong_type(client):
    assert client.post("/api/predict", json={"smiles": 42}).status_code == 422


def test_predict_rejects_extra_url_field(client):
    """No arbitrary URL fetching surface: unknown fields are simply ignored."""
    response = client.post(
        "/api/predict",
        json={"smiles": ASPIRIN, "url": "http://example.com/evil"},
    )
    assert response.status_code == 200
    assert "url" not in response.json()


def test_no_upload_endpoint_exists(client):
    for path in ("/api/upload", "/upload", "/api/fetch", "/api/model"):
        assert client.post(path, json={}).status_code in (404, 405)


# ==========================================================================
# Rate limiting and service states
# ==========================================================================


def test_rate_limit_eventually_returns_429(client):
    import api.main as api_module

    api_module._REQUEST_LOG.clear()
    codes = []
    for i in range(config.RATE_LIMIT_REQUESTS + 5):
        # Vary the molecule so the cache cannot mask the limiter.
        smiles = "C" * (2 + (i % 20)) + "O"
        codes.append(client.post("/api/predict", json={"smiles": smiles}).status_code)
    assert 429 in codes
    api_module._REQUEST_LOG.clear()


def test_model_unavailable_returns_503(client, monkeypatch):
    """The UI must get a typed service error, not a crash, when no model exists."""
    import api.main as api_module

    monkeypatch.setattr(api_module, "MODEL", None)
    monkeypatch.setattr(api_module, "MODEL_LOAD_ERROR", "simulated absence")
    response = client.post("/api/predict", json={"smiles": ASPIRIN})
    assert response.status_code == 503
    body = response.json()
    assert body["error"] == "model_unavailable"
    assert body["kind"] == "service"


def test_health_reports_model_unavailable(client, monkeypatch):
    import api.main as api_module

    monkeypatch.setattr(api_module, "MODEL", None)
    monkeypatch.setattr(api_module, "MODEL_LOAD_ERROR", "simulated absence")
    body = client.get("/api/health").json()
    assert body["status"] == "model_unavailable"
    assert body["run_id"] is None


def test_model_path_outside_repo_is_refused(monkeypatch):
    """A path-traversal attempt via the operator env var must fail loudly."""
    import api.main as api_module

    monkeypatch.setenv("MOLECULELAB_MODEL_PATH", "/etc/passwd")
    with pytest.raises(RuntimeError, match="must point inside"):
        api_module._resolve_model_path()


# ==========================================================================
# Training-set hits
# ==========================================================================


def test_exact_training_compound_is_labelled(client):
    """Predicting a training compound must be flagged, not sold as validation."""
    import json

    bundle = json.loads((ROOT / "app" / "public" / "data" / "examples.json").read_text())
    training_examples = [e for e in bundle["examples"] if e["split"] == "train"]
    if not training_examples:
        pytest.skip("no training example in the bundle")

    import api.main as api_module

    api_module._CACHE.clear()
    body = client.post(
        "/api/predict", json={"smiles": training_examples[0]["smiles"]}
    ).json()
    assert body["is_exact_training_compound"] is True
    assert "training_hit_note" in body["prediction"]
    assert body["applicability_domain"]["max_tanimoto"] == pytest.approx(1.0)
