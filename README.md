<div align="center">

# 🇯🇵 Simulasi Penurunan Populasi Jepang Pasca-Puncak (2010–2023)

### Model Logistik + Runge-Kutta Orde 4 (RK4) _from scratch_ · Berbasis Streamlit

![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)
![Streamlit](https://img.shields.io/badge/Streamlit-App-FF4B4B?logo=streamlit&logoColor=white)
![NumPy](https://img.shields.io/badge/NumPy-Numerical-013243?logo=numpy&logoColor=white)
![Jupyter](https://img.shields.io/badge/Jupyter-Notebook-F37626?logo=jupyter&logoColor=white)
![Status](https://img.shields.io/badge/Tugas-TA--10-success)

**Praktikum Pemodelan dan Simulasi · Modul 10: Runge-Kutta Methods**

[ Demo Aplikasi](#-demo--tautan) · [📓 Notebook](#-struktur-proyek) · [🎥 Video](#-demo--tautan) · [📄 Laporan](#-demo--tautan)

</div>

---

## Ringkasan

Populasi Jepang mencapai puncaknya sekitar tahun 2010, lalu turun terus setiap tahun. Proyek ini membangun **simulator numerik** yang mereplikasi tren penurunan tersebut menggunakan **model pertumbuhan logistik**, lalu mencari parameter terbaiknya sampai kurva simulasi berhimpit dengan data riil.

Poin utamanya:

- Solver **RK4 ditulis manual** (tanpa `scipy.integrate`), sesuai ketentuan TA-10.
- **Euler** diimplementasikan sebagai pembanding, untuk menunjukkan perbedaan akurasi.
- **Parameter tuning otomatis** (grid search 2 tahap) yang meminimalkan **RMSE**.
- **Plot overlay**: scatter data asli vs garis simulasi.
- **Aplikasi web interaktif** dengan Streamlit (slider parameter, metrik RMSE live, tombol auto-tune).

---

## Tujuan

1. Mengimplementasikan algoritma **RK4 secara manual** untuk menyelesaikan PDB.
2. Menerapkan model matematika (pertumbuhan logistik) pada fenomena dunia nyata.
3. Memvalidasi model dengan membandingkan simulasi terhadap **data time-series riil**.
4. Melakukan **parameter tuning** agar kurva simulasi mendekati data asli.
5. Mengomunikasikan hasil lewat aplikasi web dan video dokumentasi.

---

## Landasan Teori

### Model Logistik

$$
\frac{dy}{dt} = r\,y\left(1-\frac{y}{K}\right), \qquad y(t_0)=y_0
$$

| Simbol | Arti                                            | Satuan    |
| :----: | ----------------------------------------------- | --------- |
| $y(t)$ | Populasi pada tahun $t$                         | juta jiwa |
|  $r$   | Laju (kecepatan konvergensi menuju $K$)         | per tahun |
|  $K$   | Daya dukung / kapasitas yang dituju model       | juta jiwa |
| $y_0$  | Populasi awal, **sama persis** dengan data 2010 | juta jiwa |

> **Kenapa cocok untuk kasus pasca-puncak?**
> Kalau $y > K$, suku $(1 - y/K)$ bernilai negatif sehingga $dy/dt < 0$. Artinya populasi **menurun** menuju $K$. Jadi dengan $y_0 > K$, model logistik bisa merepresentasikan fase penurunan.

Di sekitar $K$, selisih $y-K$ mengecil dengan laju kira-kira $r$, sehingga **waktu paruh selisihnya** adalah $\ln(2)/r$.

### Metode Euler (pembanding)

$$
y_{n+1} = y_n + h\,f(t_n, y_n)
$$

Euler mengasumsikan kemiringan konstan selama satu langkah, sehingga error globalnya $O(h)$.

### Runge-Kutta Orde 4 (RK4)

$$
\begin{aligned}
k_1 &= h\,f(t_n,\; y_n)\\
k_2 &= h\,f\!\left(t_n+\tfrac{h}{2},\; y_n+\tfrac{k_1}{2}\right)\\
k_3 &= h\,f\!\left(t_n+\tfrac{h}{2},\; y_n+\tfrac{k_2}{2}\right)\\
k_4 &= h\,f(t_n+h,\; y_n+k_3)\\[4pt]
y_{n+1} &= y_n + \tfrac{1}{6}\,(k_1+2k_2+2k_3+k_4)
\end{aligned}
$$

RK4 mengambil sampel kemiringan di **4 titik** dalam satu langkah lalu merata-ratakannya secara tertimbang, sehingga error globalnya $O(h^4)$.

### Metrik Evaluasi

$$
\text{RMSE}=\sqrt{\frac{1}{N}\sum_{i=1}^{N}\left(y_i^{\text{data}}-y_i^{\text{sim}}\right)^2}
$$

---

## Struktur Proyek

```text
japan_rk4/
├── TA10_populasi_jepang_rk4.ipynb   # Notebook: load data, RK4, tuning, plot, interpretasi
├── app.py                           # Aplikasi Streamlit
├── requirements.txt                 # Dependensi
├── README.md                        # Dokumen ini
└── data/
    └── japan_population.csv         # Data populasi Jepang (kolom 1: tahun, kolom 2: populasi)
```

---

## Data

- **Cakupan:** 2010–2023 (tahunan).
- **Format:** CSV, kolom 1 = tahun atau tanggal, kolom 2 = populasi (jiwa atau juta jiwa).
- **Sumber yang disarankan:** World Bank _Population, Total for Japan_ (`POPTOTJPA647NWDB`) lewat [FRED](https://fred.stlouisfed.org/series/POPTOTJPA647NWDB), tombol _Download → CSV_.
- **Normalisasi:** nilai di atas 1 juta otomatis dibagi $10^6$ sehingga satuannya **juta jiwa**. Ini menjaga angka tetap kecil dan stabil saat simulasi.

> Angka populasi Jepang berbeda tipis antar sumber (World Bank, PBB, Biro Statistik Jepang, dll). Pilih **satu sumber** dan konsisten menyebutkannya di laporan.

Contoh isi file:

```csv
observation_date,populasi
2010-01-01,...
2011-01-01,...
```

---

## Instalasi & Cara Menjalankan

```bash
# 1. Clone repo
git clone <URL-REPO-KAMU>
cd japan_rk4

# 2. (Opsional) buat virtual environment
python -m venv venv
source venv/bin/activate        # Windows: venv\Scripts\activate

# 3. Install dependensi
pip install -r requirements.txt
```

### Jalankan Notebook

```bash
pip install jupyter
jupyter notebook TA10_populasi_jepang_rk4.ipynb
```

Atau upload ke **Google Colab** (jangan lupa upload juga `data/japan_population.csv`).

### Jalankan Aplikasi Streamlit

```bash
streamlit run app.py
```

Buka `http://localhost:8501`. Kamu bisa upload CSV lewat sidebar, atau taruh file di `data/japan_population.csv`.

---

## Alur Pengerjaan

|  #  | Tahap                     | Penjelasan                                                                |
| :-: | ------------------------- | ------------------------------------------------------------------------- |
|  1  | **Load & bersihkan data** | Ambil kolom tahun vs populasi, filter 2010–2023, normalisasi ke juta jiwa |
|  2  | **Definisi PDB**          | Fungsi `model_logistik(t, y, r, K)`                                       |
|  3  | **Solver manual**         | `rk4_solver` dan `euler_solver` (tanpa `scipy.integrate`)                 |
|  4  | **Kondisi awal**          | `y0` = populasi data tahun pertama (2010), persis sama                    |
|  5  | **Tuning manual**         | Coba-coba $(r, K)$ lalu plot berulang                                     |
|  6  | **Tuning otomatis**       | Grid search 2 tahap (kasar → halus) meminimalkan RMSE                     |
|  7  | **Visualisasi**           | Plot overlay: scatter data asli + garis simulasi                          |
|  8  | **Analisis error**        | RMSE RK4 vs Euler                                                         |
|  9  | **Interpretasi**          | Makna $r$ dan $K$                                                         |
| 10  | **Deployment**            | Streamlit Community Cloud + video dokumentasi                             |

### Potongan kode inti

```python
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
```

---

## Hasil

> Isi bagian ini setelah kamu menjalankan notebook dengan data asli.

| Metode | $r$ (per tahun) | $K$ (juta jiwa) | RMSE (juta jiwa) |
| ------ | :-------------: | :-------------: | :--------------: |
| RK4    |      `...`      |      `...`      |      `...`       |
| Euler  |      `...`      |      `...`      |      `...`       |

**Plot overlay (Data vs Simulasi):**

<!-- Ganti dengan screenshot dari notebook/app -->
<!-- ![Plot overlay](assets/overlay.png) -->

### Interpretasi Parameter

- **$K$ = `...` juta jiwa.** Model memperkirakan populasi bergerak menuju level ini. Karena $y_0 > K$, kurva menurun.
- **$r$ = `...` per tahun.** Selisih $y-K$ mengecil dengan waktu paruh $\ln(2)/r \approx$ `...` tahun.

---

## Keterbatasan

- Datanya hanya sekitar **14 titik tahunan**, dan penurunannya hampir linear. Akibatnya pasangan $(r, K)$ **tidak unik**: banyak kombinasi menghasilkan RMSE yang hampir sama. Nilai $K$ sebaiknya dibaca sebagai parameter penyesuaian kurva, bukan prediksi pasti.
- Model logistik hanya memodelkan satu variabel. Faktor nyata seperti angka kelahiran, kematian, dan migrasi **tidak dipisahkan**.
- Karena laju penurunan Jepang cukup pelan, RMSE RK4 dan Euler bisa terlihat mirip pada $h$ kecil. Perbedaannya paling jelas saat $h$ dibesarkan. Coba naikkan $h$ di aplikasi untuk melihat Euler menyimpang lebih dulu.

---

## Demo & Tautan

| Item                        | Tautan             |
| --------------------------- | ------------------ |
| Aplikasi (Streamlit)        | `ISI_LINK_DEPLOY`  |
| Video dokumentasi (YouTube) | `ISI_LINK_YOUTUBE` |
| Laporan TA-10 + TP-11       | `ISI_LINK_LAPORAN` |

### Deploy ke Streamlit Community Cloud

1. Push proyek ini ke repo GitHub (publik).
2. Buka [share.streamlit.io](https://share.streamlit.io) dan login dengan GitHub.
3. Klik **New app**, pilih repo, branch, dan file utama `app.py`.
4. Pastikan `data/japan_population.csv` ikut ter-commit.
5. Klik **Deploy**, lalu salin link ke tabel di atas.

---

## Teknologi

- **Python** · **NumPy** · **Pandas** · **Matplotlib**
- **Streamlit** untuk antarmuka web
- **Jupyter Notebook** untuk eksperimen dan dokumentasi

---

## Referensi

- Kumar, A. (2024). _Differential Equations and Simulation: An In-Depth Exploration._ Medium.
- Marathe, P. (2022). _Euler's Method and Runge Kutta 4th Order Method in Python._ Medium.
- Morales, L. (2021). _Python and Physics: Runge-Kutta Method._ Medium.
- World Bank. _Population, Total for Japan_ [POPTOTJPA647NWDB], diakses via FRED, Federal Reserve Bank of St. Louis.
- Anggara, M. B. _Modul Praktikum Pemodelan dan Simulasi, Modul 10: Runge-Kutta Methods._

---

## Penulis

**Soni Moch Leviansyah**
Mahasiswa Informatika · NIM: 301240030
Mata Kuliah: Praktikum Pemodelan dan Simulasi · Dosen: Mohammad Bayu Anggara, S.Kom., M.Kom.

<div align="center">

_"Buktikan bahwa dunia nyata bisa dijelaskan dengan matematika."_ 📐

</div>
