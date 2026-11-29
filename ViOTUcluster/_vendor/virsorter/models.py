"""One RF load per group in a worker, shared by full and region scoring."""
from functools import lru_cache
import warnings


@lru_cache(maxsize=8)
def load_model(path, threads=1):
    import joblib

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", (DeprecationWarning, FutureWarning))
        model = joblib.load(path)
    if hasattr(model.named_steps, "gs"):
        model.named_steps.gs.best_estimator_.set_params(n_jobs=threads)
    else:
        model.named_steps.rf.set_params(n_jobs=threads)
    return model
