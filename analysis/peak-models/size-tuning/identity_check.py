"""
Quick check of the peakGB size-tuning options: fit GBQR (3 bags) on the ILINet/FluSurv-NET seasons before 2018/19 with
the live UMass-peakGB feature groups plus any config overrides (key=value arguments), predict 3000 sampled training
rows and save the predictions. Run once with the reference idmodels commit and once with the branch on PYTHONPATH,
then compare the .npz files (defaults must be byte-identical).
    python identity_check.py out.npz [size_init='median' size_init_weight=0.5 ...]
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import validate_ilinet as V  # noqa: E402
from peak_common import Q_LEVELS  # noqa: E402
from idmodels.config import PeakGBQRModelConfig  # noqa: E402
from idmodels.peak import PeakGBQRModel  # noqa: E402

data = V.load_data()
cfg = PeakGBQRModelConfig(model_name="x", size_feature_groups=["core", "sb"], timing_feature_groups=["core", "holiday"],
                          num_bags=3, progress_bar=False)
for k, v in [a.split("=", 1) for a in sys.argv[2:]]:
    setattr(cfg, k, eval(v))
m = PeakGBQRModel(cfg)
m.fit(data, "2018/19", Q_LEVELS, strain=V.load_strain())
rows = m.train_rows_.sample(3000, random_state=1)
timing, size = m._predict(rows)
np.savez(sys.argv[1], timing=timing, size=size, k=rows["k"].to_numpy(), z=rows["z"].to_numpy())
