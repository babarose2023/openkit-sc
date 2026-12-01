#!/usr/bin/env bash
set -euo pipefail
# Pin deterministic single-thread BLAS matching Table S45 runtime manifest
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1

BUNDLE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TMP_RUN="$(mktemp -d /tmp/openkit-v26-verify.XXXXXX)"
trap 'rm -rf "$TMP_RUN"' EXIT

if [[ -n "${OPENKIT_PYTHON:-}" ]]; then
  PY="$OPENKIT_PYTHON"
elif command -v python3 >/dev/null 2>&1; then
  PY="$(command -v python3)"
else
  PY="$(command -v python)"
fi
echo "[ENV] Using Python: $PY (OMP/OPENBLAS/MKL/NUMEXPR = 1/1/1/1)"

echo "=== 1. Verifying Bundle SHA256 Manifest ==="
(cd "$BUNDLE_DIR" && sha256sum -c MANIFEST_SHA256.txt --quiet)
echo "  [OK] 100% SHA256 manifest verified."

echo "=== 2. Verifying openkit_sc v2.1.0 Core Composite SHA256 (bitwise backward-compatible with v2.0.0) ==="
BUNDLE_DIR="$BUNDLE_DIR" "$PY" - <<'PY'
import hashlib, os
from pathlib import Path
pkg = Path(os.environ["BUNDLE_DIR"]) / "openkit_sc/openkit_sc"
h = hashlib.sha256()
for fn in sorted(["transfer.py", "inference.py", "pipeline.py", "baselines.py"]):
    h.update((pkg / fn).read_bytes())
expected = "f060205885a884458e2e5fa6f16e140d729037f7736130b514e41a6a4613236b"
assert h.hexdigest() == expected, f"Core SHA256 mismatch: {h.hexdigest()} != {expected}"
print(f"  [OK] openkit_sc v2.1.0 composite SHA256 verified ({h.hexdigest()}).")
PY

echo "=== 3. Running Isolated /tmp Synthetic Theorem 1 & 2 Conservation ==="
PYTHONPATH="$BUNDLE_DIR/openkit_sc" "$PY" - <<'PY'
import numpy as np
import pandas as pd
from openkit_sc import OpenKitTransferModel, run_openkit_v2

rng = np.random.default_rng(2026)
n_ref, n_q, G = 450, 480, 120
X_ref = np.abs(rng.normal(1.2, 0.5, (n_ref, G))).astype(np.float32)
y_ref = np.repeat([0, 1, 2], n_ref // 3)
d_ref = np.array([f"R{i%6}" for i in range(n_ref)])
for k in range(3):
    X_ref[y_ref == k, k*20:(k+1)*20] += 3.0
X_q = np.abs(rng.normal(1.2, 0.5, (n_q, G))).astype(np.float32)
y_q_true = np.repeat([0, 1, 2, 3], n_q // 4)
d_q = np.array([f"D{i%12}" for i in range(n_q)])
c_q = np.array([0 if int(d[1:]) < 6 else 1 for d in d_q], dtype=np.int32)
for k in range(4):
    X_q[y_q_true == k, k*20:(k+1)*20] += 3.0
X_q[(c_q == 1) & (y_q_true == 0), 85:95] += 2.5

mdl = OpenKitTransferModel(n_hvgs=100, seed=42).fit(np.log1p(X_ref), y_ref, d_ref, ["S0", "S1", "S2"])
pred = mdl.predict_query(np.log1p(X_q))
u_d = sorted(set(d_q))
covs = pd.DataFrame({"age": [float(25 + 4 * int(d[1:])) for d in u_d], "sex": [float(int(d[1:]) % 2) for d in u_d]}, index=u_d)
res = run_openkit_v2(X_q, np.log1p(X_q), d_q, c_q, pred, donor_covariates=covs, n_ood_clusters=2, seed=42)
assert float(res["max_err"]) < 1e-13 and float(res["donor_max_err"]) < 1e-13
print(f"  [OK] Synthetic Theorem 2 conservation verified: beta_err={res['max_err']:.2e}, donor_err={res['donor_max_err']:.2e}")
PY

echo "=== 4. Running End-to-End REAL HUMAN BMMC Fold A (Omit Myeloid+B) Verification ==="
BUNDLE_DIR="$BUNDLE_DIR" PYTHONPATH="$BUNDLE_DIR/openkit_sc" "$PY" - <<'PY'
import json, os
from pathlib import Path
import numpy as np
import scipy.sparse as sp
from openkit_sc import (
    OpenKitTransferModel, covariate_adjusted_3way_eb, evaluate_tie_safe_risk_coverage,
    labels_to_onehot, normalize_log1p_cp10k, run_openkit_v2,
)

ddir = Path(os.environ["BUNDLE_DIR"]) / "data"
z = np.load(ddir / "V20_RealData_BMMC_FoldA_OmitMyeloidB_Verify.npz", allow_pickle=True)
exp = json.loads((ddir / "V20_RealData_BMMC_FoldA_ExpectedMetrics.json").read_text())

Xr = sp.csr_matrix((z["Xr_data"], z["Xr_indices"], z["Xr_indptr"]), shape=tuple(z["Xr_shape"]))
Xq = sp.csr_matrix((z["Xq_data"], z["Xq_indices"], z["Xq_indptr"]), shape=tuple(z["Xq_shape"]))
_, Xr_log = normalize_log1p_cp10k(Xr, lib_sizes=z["Xr_lib"])
Xcp_q, Xlog_q = normalize_log1p_cp10k(Xq, lib_sizes=z["Xq_lib"])

mdl = OpenKitTransferModel(n_hvgs=1000, seed=42).fit(Xr_log, z["yr5"], z["dr5"], list(z["st5"]))
pred = mdl.predict_query(Xlog_q)
ok = run_openkit_v2(Xcp_q, Xlog_q, z["dq"], z["cq"], pred, seed=42)
gt = covariate_adjusted_3way_eb(Xcp_q, z["dq"], z["cq"], labels_to_onehot(z["yq7"], 7))
em = (0.5 * (gt["e_case"] + gt["e_ctrl"]) > 0.10)
ev = evaluate_tie_safe_risk_coverage({"OpenKit_v2_EB": ok}, gt["est_shift"], gt["est_within"], em, true_unident=gt["est_unident"])

ood_rec = round(float(pred["is_ood"][np.isin(z["major_q"], ["Myeloid_Mono_DC", "B_Lineage"])].mean()), 4)
aurc = round(float(ev["AURC_AllExpressed"].iloc[0]), 4)
far10 = round(float(ev["FAR_cov10"].iloc[0]), 4)
assert float(ok["max_err"]) < 1e-13, f"Real BMMC Theorem 2 err too high: {ok['max_err']}"
assert abs(ood_rec - exp["ood_recall_omitted_myeloid_b"]) < 1e-3, f"OOD recall mismatch: {ood_rec} vs {exp['ood_recall_omitted_myeloid_b']}"
assert abs(aurc - exp["aurc_all_expressed"]) < 1e-3, f"AURC mismatch: {aurc} vs {exp['aurc_all_expressed']}"
assert abs(far10 - exp["far_cov10"]) < 1e-3, f"FAR10 mismatch: {far10} vs {exp['far_cov10']}"
pred2 = OpenKitTransferModel(n_hvgs=1000, seed=42).fit(Xr_log, z["yr5"], z["dr5"], list(z["st5"])).predict_query(Xlog_q)
assert float(np.max(np.abs(pred["d_cos"] - pred2["d_cos"]))) == 0.0
assert float(np.max(np.abs(pred["p_ens"] - pred2["p_ens"]))) == 0.0
print(f"  [OK] REAL HUMAN BMMC Fold A verified (1-thread repeat max|diff|=0.0): OOD_recall={ood_rec:.4f}, AURC={aurc:.4f}, FAR10={far10:.4f}, beta_err={ok['max_err']:.2e}")
PY

echo "=== 5. Recomputing v26 E-MTAB-10026 (96d) + Wilk (13d) + BMMC CaseOnly 4-Method S_insuff Core Comparisons (Zero Workspace Paths!) ==="
"$PY" "$BUNDLE_DIR/scripts/reproduce_sinsuff_external_validation.py" --bundle-dir "$BUNDLE_DIR" --out-dir "$TMP_RUN"

echo "=== 6. Recomputing & Verifying Table S56 Known-Injection Semi-Synthetic Stress Test (Zero Workspace Paths!) ==="
"$PY" "$BUNDLE_DIR/scripts/P2_OpenKit_v27_01_composite_null_calibration.py" --bundle-dir "$BUNDLE_DIR" --out-dir "$TMP_RUN" --verify

echo "=== 7. Running Bundled openkit_sc/tests/test_openkit_sc.py (All 8 Unit Tests) ==="
BUNDLE_DIR="$BUNDLE_DIR" PYTHONPATH="$BUNDLE_DIR/openkit_sc" "$PY" - <<'PY'
import importlib.util, os
from pathlib import Path
spec = importlib.util.spec_from_file_location("tmod", Path(os.environ["BUNDLE_DIR"]) / "openkit_sc/tests/test_openkit_sc.py")
mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
tests = [fn for fn in dir(mod) if fn.startswith("test_")]
for t in tests:
    getattr(mod, t)()
    print(f"  [PASS] {t}")
print(f"  [OK] All {len(tests)}/{len(tests)} openkit_sc unit tests passed.")
PY

echo "=== 8. Verifying openkit-sc CLI Entry Point ==="
PYTHONPATH="$BUNDLE_DIR/openkit_sc" "$PY" -m openkit_sc.cli --help >/dev/null
echo "  [OK] openkit_sc.cli --help exited cleanly."
echo "[ALL 8/8 REPRODUCIBILITY_FINAL CHECKS PASSED (SYNTHETIC + REAL BMMC + STANDALONE S51/S55 + STANDALONE S56 STRESS TEST)]"
