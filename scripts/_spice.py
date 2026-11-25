"""Run the spice/*.cir decks with any 2N7000 model, without editing them.

The decks are written for the starting-guess VDMOS model (an `M` device).
run_deck() makes a temporary copy that swaps in another model, overrides
`.param` values and renames the output files, runs ngspice [ngspice47] and
returns the `meas`/`print` results. Vendor models are usually `.subckt`
wrappers, so the `M` line becomes an `X` line for those.
"""
import re
import shutil
import subprocess
import sys

from _common import ROOT

SPICE = ROOT / "spice"

# name -> (include file relative to spice/, element prefix, model/subckt name)
MODELS = {
    "guess": ("models/2n7000_vdmos_guess.lib", "M", "M2N7000_GUESS"),
    "onsemi": ("models/2n7000_vendor.lib", "X", "2N7000"),     # git-ignored, you add it
    "fit": ("models/2n7000_vdmos_fit.lib", "M", "M2N7000_FIT"),  # scripts/10_fit_vdmos.py
}


def have(model):
    return (SPICE / MODELS[model][0]).exists()


def run_deck(deck, model="guess", params=None, tag=None):
    """Run spice/<deck>.cir with `model`; returns (dict of name -> float, tag).

    Output files ../data/spice_<x>.txt become ../data/spice_<x>_<tag>.txt
    (tag defaults to the model name; "guess" keeps the original names).
    """
    if shutil.which("ngspice") is None:
        sys.exit("ngspice not found - on macOS: brew install ngspice")
    inc, prefix, name = MODELS[model]
    if not (SPICE / inc).exists():
        sys.exit(f"missing spice/{inc} - see spice/models/README.md")
    tag = tag if tag is not None else ("" if model == "guess" else model)
    text = (SPICE / f"{deck}.cir").read_text()
    text = text.replace("models/2n7000_vdmos_guess.lib", inc)
    text = re.sub(r"^M(\w+)(\s+\S+\s+\S+\s+\S+)\s+M2N7000_GUESS",
                  lambda m: f"{prefix}{m.group(1)}{m.group(2)} {name}", text, flags=re.M)
    for k, v in (params or {}).items():
        text, n = re.subn(rf"(^\.param\b.*?\b{k}=)\S+", rf"\g<1>{v}", text, flags=re.M | re.I)
        if n != 1:
            raise ValueError(f"{deck}.cir has no .param {k}")
    if tag:
        text = re.sub(r"(\.\./data/spice_\w+?)\.txt", rf"\1_{tag}.txt", text)
    tmp = SPICE / f"_run_{tag or 'guess'}_{deck}.cir"
    tmp.write_text(text)
    try:
        out = subprocess.run(["ngspice", "-b", tmp.name], cwd=SPICE, capture_output=True, text=True).stdout
    finally:
        tmp.unlink()
    res = {}
    for m in re.finditer(r"^([\w()@\[\]\-]+)\s*=\s*([-+0-9.eE]+)", out, flags=re.M):
        res[m.group(1).lower()] = float(m.group(2))
    return res, tag
