# Lipidomics lipid networks

Draw "network" plots that link lipids to clinical outcomes. Lipid families are on the left and outcomes on the right, with one line for every lipid–outcome association with p < 0.1.

![Example network plot (fake data)](examples/Lipid_RBANS_network_slope_width.png)

> ⚠️ **All data in this repository is FAKE.**
> The files in `example_data/` were generated at random by `make_example_data.py`. They only copy the *column layout* of real PreventE4 model output so you can test the code. The estimates and p values are random numbers, and the plots in `examples/` are not study results.

## What the plot shows
- **Left:** lipids grouped into DHA, EPA, DPA, AA and LA families (each parent fatty acid with its metabolites), plus ratios.
- **Right:** the 6 RBANS cognitive indexes, or 21 regional MRI measures grouped as hippocampal volume, prefrontal thickness and language-area thickness.
- **Line colour:** red = positive estimate, blue = negative estimate.
- **Line style:** solid = p < 0.05, dashed = 0.05 ≤ p < 0.1.
- **Line width** (lipid × time plots only): proportional to |estimate|.

Two plots are made for each outcome set:
- `*_slope_width.png`: baseline lipid × time, i.e. lipid level vs. rate of change (`L:Time_yr` term)
- `*_baseline.png`: lipid level vs. outcome level (`L` term)

## How to run it

### 1. Get the code
```bash
git clone https://github.com/YUNINGHUANG1996/lipidomics-lipid-networks.git
cd lipidomics-lipid-networks
```

### 2. Install Python packages (Python 3.8+)
```bash
pip install -r requirements.txt
```

### 3. Try it on the fake example files
```bash
python3 network_plot.py \
  --rbans example_data/Lipid_x_RBANS_LMEM_results.csv \
  --mri example_data/Lipid_x_RegionalMRI_LMEM_results_hippocampal.csv,example_data/Lipid_x_RegionalMRI_LMEM_results_prefrontal.csv,example_data/Lipid_x_RegionalMRI_LMEM_results_language.csv \
  --outdir my_first_run
```
You can give `--rbans` alone, `--mri` alone, or both. Separate several MRI files with commas.

Prefer Jupyter? Start Jupyter in this folder, open `network_plots.ipynb`, and run all cells.

### 4. Run it on your own results
Put your results CSVs in a folder (for example `data/`, which git ignores), then:
```bash
python3 network_plot.py --rbans data/my_rbans_results.csv --mri data/my_mri_results.csv --outdir results
```

### Options
| Option | Default | What it does |
|---|---|---|
| `--rbans` | – | Lipid × RBANS results CSV |
| `--mri` | – | Lipid × regional MRI results CSV(s), comma-separated |
| `--outdir` | `network_plots` | Where the PNGs go |
| `--model` | `m4` | Which model's rows to plot (value of the `model` column) |

## Input files
Mixed-model (LMEM) results, one row per lipid × outcome × model term. Required columns:

| Column | Meaning |
|---|---|
| `matrix` | `Plasma` or `CSF` (one panel each) |
| `predictor` | Lipid name, e.g. `DHA`, `X17.HDHA`, `DHA/AA` |
| `outcome` (RBANS) or `region` (MRI) | Outcome name, e.g. `Total scale`, `Bilateral hippocampus` |
| `unit` (MRI only) | `mm3` for volumes, `mm` for thickness |
| `model` | Model name, e.g. `m4` |
| `term` | `L` (lipid main effect) and `L:Time_yr` (lipid × time) |
| `estimate`, `p` | Effect estimate and p value |
| `N_subjects` | Shown in the panel title |

Open any file in `example_data/` to see the exact layout. Outcome and lipid names must match the lists at the top of `network_plot.py` (`FAMILIES`, `RBANS_GROUPS`, `MRI_GROUPS`). Edit those lists to add, drop or reorder lipids and outcomes.

## Make new fake data
```bash
python3 make_example_data.py example_data
```
