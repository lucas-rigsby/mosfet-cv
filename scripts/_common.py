from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FIGS = ROOT / "figs"
DIGITIZED = ROOT / "data" / "digitized"
FIGS.mkdir(exist_ok=True)


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(FIGS / f"{name}.{ext}")
    print(f"wrote figs/{name}.pdf/.png")
