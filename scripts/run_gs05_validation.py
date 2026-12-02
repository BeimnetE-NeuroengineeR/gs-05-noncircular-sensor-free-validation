import shutil, subprocess
from pathlib import Path
import matplotlib.pyplot as plt, pandas as pd

RESULTS_DIR, FIGURES_DIR = Path("results"), Path("figures")
JULIA_SRC = Path("src/noncircular_sensor_free.jl")

def main() -> None:
    RESULTS_DIR.mkdir(exist_ok=True); FIGURES_DIR.mkdir(exist_ok=True)
    out_csv = RESULTS_DIR / "noncircular_validation.csv"
    assert shutil.which("julia") and JULIA_SRC.exists(), "Julia runtime and src/noncircular_sensor_free.jl required."
    subprocess.run(["julia", str(JULIA_SRC), str(out_csv)], check=True)
    df = pd.read_csv(out_csv)

    plt.rcParams.update({"font.family": "sans-serif", "font.size": 10})
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.3), dpi=300)
    palette = {
        "Mean_GSR": "#4C72B0",
        "Lag_Adjusted_GSR": "#DD8452",
        "SVD_Sensor_Free_Reg": "#2A9D8F",
        "Oracle_Arousal_Protected_Reg": "#264653",
    }
    for m, grp in df.groupby("method"):
        grp = grp.sort_values("vasc_amp")
        axes[0].plot(grp["vasc_amp"], grp["noncircular_arousal_r2"], marker="o", linewidth=2.0, label=m, color=palette.get(m))
        axes[1].plot(grp["vasc_amp"], grp["true_vasc_r2"], marker="s", linewidth=2.0, label=m, color=palette.get(m))
    axes[0].set_title("A. Non-Circular True Arousal R2", fontweight="bold", loc="left")
    axes[0].set_xlabel("Vascular Noise Amplitude"); axes[0].set_ylabel("R2 with Ground-Truth Arousal")
    axes[0].grid(True, linestyle=":", alpha=0.5)
    axes[1].set_title("B. Residual True Vascular Leakage R2", fontweight="bold", loc="left")
    axes[1].set_xlabel("Vascular Noise Amplitude"); axes[1].set_ylabel("R2 with Ground-Truth Vascular")
    axes[1].grid(True, linestyle=":", alpha=0.5)
    axes[1].legend(frameon=False, fontsize=8.5)
    plt.tight_layout()
    fig.savefig(FIGURES_DIR / "gs05_noncircular_validation.png", bbox_inches="tight")
    print("Completed gs-05 non-circular sensor-free ground-truth validation.")

if __name__ == "__main__":
    main()
