from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FIGS = ROOT / "figs"
DIGITIZED = ROOT / "data" / "digitized"
FIGS.mkdir(exist_ok=True)


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(FIGS / f"{name}.{ext}")
    print(f"wrote figs/{name}.pdf/.png")

# Which vendor's digitized curves the figure scripts compare against.
# Files: data/digitized/2n7000_<VENDOR>_{iss,oss,rss}.csv
VENDOR = "onsemi"   # "microchip" curves are also in data/digitized/
