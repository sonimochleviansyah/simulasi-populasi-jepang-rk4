import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


# ---------- 1. Load & bersihkan data ----------
def load_data(path, tahun_awal=2010, tahun_akhir=2023):
    """CSV: kolom 1 = tahun/tanggal, kolom 2 = populasi (jiwa atau juta jiwa)."""
    df = pd.read_csv(path)
    waktu = df.iloc[:, 0].astype(str).str[:4].astype(int)
    nilai = pd.to_numeric(df.iloc[:, 1], errors="coerce")
    data = pd.DataFrame({"tahun": waktu, "populasi": nilai}).dropna()
    data = data[(data.tahun >= tahun_awal) & (data.tahun <= tahun_akhir)]
    data = data.sort_values("tahun").reset_index(drop=True)
    if data.populasi.max() > 1e6:          # jiwa -> juta jiwa (normalisasi skala)
        data["populasi"] = data.populasi / 1e6
    return data


# ---------- 2. Model logistik ----------
def model_logistik(t, y, r, K):
    """dy/dt = r * y * (1 - y/K). Kalau y > K, dy/dt < 0 -> populasi turun."""
    return r * y * (1 - y / K)


# ---------- 3. Solver manual (tanpa scipy.integrate) ----------
def euler_solver(f, y0, t0, t_end, h, *args):
    n = int(round((t_end - t0) / h))
    t = t0 + h * np.arange(n + 1)
    y = np.zeros(n + 1)
    y[0] = y0
    for i in range(n):
        y[i + 1] = y[i] + h * f(t[i], y[i], *args)
    return t, y


def rk4_solver(f, y0, t0, t_end, h, *args):
    n = int(round((t_end - t0) / h))
    t = t0 + h * np.arange(n + 1)
    y = np.zeros(n + 1)
    y[0] = y0
    for i in range(n):
        k1 = h * f(t[i], y[i], *args)
        k2 = h * f(t[i] + h / 2, y[i] + k1 / 2, *args)
        k3 = h * f(t[i] + h / 2, y[i] + k2 / 2, *args)
        k4 = h * f(t[i] + h, y[i] + k3, *args)
        y[i + 1] = y[i] + (k1 + 2 * k2 + 2 * k3 + k4) / 6
    return t, y


# ---------- 4. Error & tuning ----------
def simulasi_di_tahun_data(solver, r, K, y0, tahun, h):
    t, y = solver(model_logistik, y0, tahun[0], tahun[-1], h, r, K)
    idx = np.round((tahun - tahun[0]) / h).astype(int)
    return t, y, y[idx]


def rmse(obs, sim):
    return float(np.sqrt(np.mean((np.asarray(obs) - np.asarray(sim)) ** 2)))


def grid_search(solver, y0, tahun, obs, h,
                r_range=(0.001, 0.5), K_range=(60.0, 127.0), n=40):
    """Grid search 2 tahap (kasar -> halus) untuk minimalkan RMSE."""
    best = (None, None, np.inf)
    for _ in range(2):
        for r in np.linspace(*r_range, n):
            for K in np.linspace(*K_range, n):
                _, _, sim = simulasi_di_tahun_data(solver, r, K, y0, tahun, h)
                if not np.all(np.isfinite(sim)):
                    continue
                e = rmse(obs, sim)
                if e < best[2]:
                    best = (r, K, e)
        dr = (r_range[1] - r_range[0]) / n * 2
        dK = (K_range[1] - K_range[0]) / n * 2
        r_range = (max(1e-4, best[0] - dr), best[0] + dr)
        K_range = (max(1.0, best[1] - dK), best[1] + dK)
    return best


# ======================= STREAMLIT UI =======================
import os
import streamlit as st

st.set_page_config(page_title="Simulasi Populasi Jepang (RK4)", layout="wide")
st.title("Simulasi Penurunan Populasi Jepang 2010-2023")
st.caption("Model logistik dengan solver Runge-Kutta Orde 4 (manual) vs Euler")

upload = st.sidebar.file_uploader("Upload CSV (tahun, populasi)", type="csv")
path = upload if upload is not None else "data/japan_population.csv"
if upload is None and not os.path.exists(path):
    st.warning("Upload CSV dulu, atau taruh file di data/japan_population.csv")
    st.stop()

data = load_data(path)
tahun = data.tahun.values.astype(float)
obs = data.populasi.values
y0 = float(obs[0])

st.sidebar.header("Parameter")
h = st.sidebar.select_slider("Step size h (tahun)", options=[1.0, 0.5, 0.1, 0.05], value=0.1)
r = st.sidebar.slider("r (laju)", 0.001, 0.5, 0.05, 0.001)
K = st.sidebar.slider("K (juta jiwa)", 60.0, 127.0, 115.0, 0.1)

if st.sidebar.button("Auto-tune (grid search RK4)"):
    rb, Kb, eb = grid_search(rk4_solver, y0, tahun, obs, h)
    st.sidebar.success(f"r={rb:.5f}, K={Kb:.2f}, RMSE={eb:.4f}")
    r, K = float(rb), float(Kb)

t_rk, y_rk, sim_rk = simulasi_di_tahun_data(rk4_solver, r, K, y0, tahun, h)
t_eu, y_eu, sim_eu = simulasi_di_tahun_data(euler_solver, r, K, y0, tahun, h)

c1, c2, c3 = st.columns(3)
c1.metric("RMSE RK4 (juta jiwa)", f"{rmse(obs, sim_rk):.4f}")
c2.metric("RMSE Euler (juta jiwa)", f"{rmse(obs, sim_eu):.4f}")
c3.metric("y0 (2010, juta jiwa)", f"{y0:.2f}")

fig, ax = plt.subplots(figsize=(9, 4.5))
ax.scatter(tahun, obs, color="black", label="Data asli", zorder=3)
ax.plot(t_rk, y_rk, label="RK4")
ax.plot(t_eu, y_eu, "--", label="Euler")
ax.set_xlabel("Tahun"); ax.set_ylabel("Populasi (juta jiwa)")
ax.legend(); ax.grid(alpha=0.3)
st.pyplot(fig)

with st.expander("Data"):
    st.dataframe(data)
