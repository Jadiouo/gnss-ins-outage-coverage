"""Phone-model name normalisation across GSDC 2020 / 2022 / 2023 (folder names, gnss_log header Model strings, marketing names).
canon_model(raw) -> canonical key (lowercase; Samsung phones use the model code where the data proves the identity).
Unknown strings are returned normalised (lowercase, no spaces) -- never raises -- and listed by `is_known`.
Evidence for each merge is in MERGE_EVIDENCE (filled from gnss_log header audit, runs/r_est_20261024/headers_audit.csv)."""
import re

# normalised raw (lowercase, only [a-z0-9]) -> canonical
_MAP = {
    # Google
    "pixel4": "pixel4", "googlepixel4": "pixel4",
    "pixel4xl": "pixel4xl", "googlepixel4xl": "pixel4xl",
    "pixel4modded": "pixel4-modded", "pixel4xlmodded": "pixel4xl-modded",   # 2020 "Modded" = modified-GNSS-config units, kept separate
    "pixel5": "pixel5", "googlepixel5": "pixel5",
    "pixel5a": "pixel5a", "googlepixel5a": "pixel5a",
    "pixel6pro": "pixel6pro", "googlepixel6pro": "pixel6pro",
    "pixel7": "pixel7", "googlepixel7": "pixel7",
    "pixel7pro": "pixel7pro", "googlepixel7pro": "pixel7pro",
    # Xiaomi
    "mi8": "mi8", "xiaomimi8": "mi8",
    # Samsung (model code is the canonical key)
    "galaxys20ultra": "sm-g988b", "samsunggalaxys20ultra": "sm-g988b", "samsungs20ultra": "sm-g988b", "smg988b": "sm-g988b",
    "samsungs22ultra": "sm-s908b", "galaxys22ultra": "sm-s908b", "sms908b": "sm-s908b",
    "samsungs21ultra": "samsungs21ultra",
    "smg955f": "sm-g955f", "sma205u": "sm-a205u", "sma217m": "sm-a217m", "sma226b": "sm-a226b", "sma325f": "sm-a325f",
    "sma505g": "sm-a505g", "sma600t": "sm-a600t", "samsunga325g": "samsunga325g",
}
# strings whose identity is NOT merged (identical-looking but unproven) -- documented for the audit
NOT_MERGED = {"samsungs21ultra": "no second string for this phone in the data; kept as-is", "samsunga325g": "name differs from sm-a325f/sm-a326b; no header evidence, kept separate"}
MERGE_EVIDENCE = {
    "sm-s908b": "INFERENCE. 2023 gnss_log headers are anonymised (Model: null) so no direct proof. Hardware signature: samsungs22ultra (1 trace) and sm-s908b (7 traces) both report BDS_B2A_P "
                "(8/8) and 100 Hz accel + 100 Hz gyro; sm-g988b / samsungs21ultra / Galaxy S20 Ultra never do (0 B2a, gyro 50 Hz). SM-S908x = Galaxy S22 Ultra model code (public knowledge, not checked in-session).",
    "sm-g988b": "2022 header Model='Galaxy S20 Ultra' (Manufacturer Samsung); 2023 folder 'sm-g988b' has null header. Same signature: no BDS_B2A, gyro 50 Hz, accel 50 or 100 Hz. SM-G988B = S20 Ultra code (public knowledge).",
}   # full table: runs/r_est_20261024/model_evidence.csv


def norm_key(raw):
    return re.sub(r"[^a-z0-9]", "", str(raw).lower())


def canon_model(raw):
    k = norm_key(raw)
    return _MAP.get(k, k)


def is_known(raw):
    return norm_key(raw) in _MAP


def family(canon):
    c = canon_model(canon)
    if c.startswith("pixel"):
        return "google"
    if c == "mi8":
        return "xiaomi"
    if c.startswith("sm-") or c.startswith("samsung"):
        return "samsung"
    return "other"


def mapping_rows(raw_names):
    """[(raw, canonical, known)] for a list of raw strings (deduplicated, sorted)."""
    return [(r, canon_model(r), is_known(r)) for r in sorted(set(raw_names))]
