# single_subject_network
This shows how single subject networks are created and their subsequent parameters derived as well as mapped to the metabolic space for visualization. This is realted to the current paper in review 

(Geist, Barbara Katharina and Grentner, Alexander Michael and Calabretta, Raffaella and Einspieler, Holger and Fischer, Joel and Kiefer, Florian and Kulterer, Oana C. and Menche, Jörg and Nakuz, Thomas and Rasul, Sazan and Smajlovic, Adna and Spielvogel, Clemens P. and Tsomaia, Dato and Vraka, Chrysoula and Yu, Josef and Grünert, Stefan and Hacker, Marcus, A Deterministic Organ-network Biomarker From Routine FDG-PET)  Available at http://dx.doi.org/10.2139/ssrn.7386675


## Single Subject Networks


### 1. Single-subject network

For each scan, every organ is a node and edges are derived based on ratio between organs.


$$
A_{ij} =
\begin{cases}
\ln\!\left(\dfrac{SUV_i}{SUV_j}\right) & \text{if } \dfrac{SUV_i}{SUV_j} \geq \tau \\
0 & \text{otherwise}
\end{cases}
$$

with default threshold $\tau = 1.5$. Rows are sources, columns are targets.

### 2. Heterogeneity

The network is symmetrised and its graph Laplacian is computed:

$$$
LE = \sum_{k=1}^{n} \left| \lambda_k - \frac{2m}{n} \right|, \qquad m = \frac{1}{2}\sum_{i,j} W_{ij}
$$
LE = \sum_{k=1}^{n} \left| \lambda_k - \frac{2m}{n} \right|, \qquad m = \frac{1}{2}\sum_{i,j} W_{ij}
$$


### 3. Clearance

Clearance is the **out-strength of the kidney node**,the sum of all outgoing edge weights from the kidneys:

$$
\text{Clearance} = \sum_j A_{\text{kidney},\,j}
$$
 

## Installation
Requires Python >= 3.8 
and numpy, pandas, matplot lib


```bash
git clone https://github.com/NUKMED-VIE/single_subject_network.git
cd single_subject_network
pip install numpy pandas matplotlib
```


uncommetn the test function and run with:
```bash
python ssn_analysis.py
```


## Input

| ID  | clinical category | Fat  | Muscle | Spleen | Pancreas | Liver | Kidneys | Aorta |
|-----|-------------------|------|--------|--------|----------|-------|---------|-------|
| S01 | cancer            | 0.52 | 1.02   | 2.65   | 2.12     | 2.90  | 2.99    | 2.71  |
| S02 | cancer            | 0.42 | 0.61   | 1.65   | 1.10     | 2.15  | 2.60    | 1.84  |

- Organ columns must contain SUVmean values.
- Exactly one organ column must contain `kidney` in its name (case-insensitive).
- Rows with a missing, non-numeric or non-positive organ value are skipped (parameters are `NaN`, matrix is `None`).



## Outputs

| File                                  | Description                                                                                                   |
|---------------------------------------|---------------------------------------------------------------------------------------------------------------|
| `metabolic_space_2d.png`              | Scatter plot of clearance vs. heterogeneity per defined category                                              |
| `metabolic_space_1d_projection.png`   | Metabolic displacement index based on metabolic 2d space                                                       |


## Methods

### `generate_ssn(data, organ_list, threshold=1.5)`

Builds one network per row of data input (dataframe), returns the network paramters and matrices of each organ ration network

| Argument     | Type           | Description                                          |
|--------------|----------------|------------------------------------------------------|
| `data`       | `pandas DataFrame` | One row per scan, containing the organ columns       |
| `organ_list` | `list[str]`    | Organ column names, one must contain `"kidney"`      |
| `threshold`  | `float`        | Minimum SUV ratio for an edge (default `1.5`)        |

the edge threshold can be defined and subsequntyl affects the genrated network paramters returned. Edges below the threhsold weill be dropped and not used to calculate the network paramters. 

### `visualize_metabolic_space(clearance, heterogeneity, categories, color_scheme, outdir)`

Plots the 2D metabolic space and the 1D projection.

| Argument        | Type                  | Description                                                                                 |
|-----------------|-----------------------|---------------------------------------------------------------------------------------------|
| `clearance`     | list                  | Clearance value per scan                                                                    |
| `heterogeneity` | list                  | Heterogeneity value per scan                                                                |
| `categories`    | list                  | Group label per scan                                                                        |
| `color_scheme`  | `dict` or `str`       | `{category: color}` (only these categories are plotted, in this order) or a matplotlib colormap name|
| `outdir`        | `str`                 | Output directory, created if missing                  


## Citation

If you use this code or methodological approach derived from this code or concept please cite: 

Geist, Barbara Katharina and Grentner, Alexander Michael and Calabretta, Raffaella and Einspieler, Holger and Fischer, Joel and Kiefer, Florian and Kulterer, Oana C. and Menche, Jörg and Nakuz, Thomas and Rasul, Sazan and Smajlovic, Adna and Spielvogel, Clemens P. and Tsomaia, Dato and Vraka, Chrysoula and Yu, Josef and Grünert, Stefan and Hacker, Marcus, A Deterministic Organ-network Biomarker From Routine FDG-PET, http://dx.doi.org/10.2139/ssrn.7386675
