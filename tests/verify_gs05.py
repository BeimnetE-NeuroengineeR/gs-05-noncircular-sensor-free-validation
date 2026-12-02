from pathlib import Path
import pandas as pd

def main():
    p = Path("results/noncircular_validation.csv")
    assert p.exists(), "Run scripts/run_gs05_validation.py first."
    df = pd.read_csv(p)
    piv = df.pivot(index="vasc_amp", columns="method", values="noncircular_arousal_r2")
    assert (piv["SVD_Sensor_Free_Reg"] > piv["Mean_GSR"]).all(), "Expected SVD_Sensor_Free_Reg > Mean_GSR on non-circular arousal R2."
    assert (piv["SVD_Sensor_Free_Reg"] > piv["Lag_Adjusted_GSR"]).all(), "Expected SVD_Sensor_Free_Reg > Lag_Adjusted_GSR on non-circular arousal R2."
    vasc_piv = df.pivot(index="vasc_amp", columns="method", values="true_vasc_r2")
    assert vasc_piv.loc[1.5, "SVD_Sensor_Free_Reg"] > vasc_piv.loc[0.3, "SVD_Sensor_Free_Reg"], "Expected higher vascular leakage at vasc_amp=1.5 vs 0.3."
    sel_piv = df.pivot(index="vasc_amp", columns="method", values="selectivity")
    assert (sel_piv["Oracle_Arousal_Protected_Reg"] > sel_piv["SVD_Sensor_Free_Reg"]).all(), "Expected Oracle selectivity above SVD_Sensor_Free_Reg."
    print("ALL GS-05 VERIFICATION GATES PASSED.")

if __name__ == "__main__":
    main()
