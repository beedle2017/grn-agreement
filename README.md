# grn-agreement

How much do two gene regulatory network (GRN) inference methods agree when run on the same data?

This repo infers GRNs with **SCODE** [1] and **CellOracle** [2] on two single-cell RNA-seq datasets of haematopoiesis, then compares the networks directly:

| Species | Dataset | Loaded via | TFs compared |
|---|---|---|---|
| Mouse | Myeloid progenitors, Paul et al. 2015 [3] | `celloracle.data.load_Paul2015_data()` | 90 |
| Human | CD34+ bone marrow, Setty et al. 2019 [4] | `scvelo.datasets.bonemarrow()` | 486 |

Both methods run on the same gene set: the transcription factors that appear in the scRNA-seq data and in CellOracle's base GRN (the mouse scATAC atlas base GRN and the human promoter base GRN). Each method produces an `N x N` weight matrix with **rows = regulators, columns = targets**.

- **SCODE** fits a linear ODE along pseudotime: diffusion pseudotime (DPT) for mouse, Palantir pseudotime for human. The result is averaged over 100 independent runs.
- **CellOracle** fits regularised regressions per target gene, limited to the TF–target links that the base GRN allows.

## Key findings

The two methods produce **largely unrelated networks** on both datasets.

- **No weight correlation.** Pearson r is −0.07 for mouse and 0.005 for human. The Frobenius distance between the normalised matrices is about 1.41–1.46, which is about √2, the value expected for unrelated matrices.
- **Sign agreement at chance level.** Where both methods predict an edge, they agree on activation vs. repression only about 48% (mouse) and 50% (human) of the time.
- **CellOracle edges are not recovered by SCODE.** Using CellOracle as the reference, SCODE scores an AUROC of 0.47 (mouse) and 0.55 (human).
- **The strongest edges do not overlap.** In mouse, only 2 of the top 50 edges (4%) and 7 of the top 100 (7%) are shared. Overlap grows only as K approaches the total number of edges.
- **Edge-set overlap without thresholding is misleading.** With no threshold, Jaccard is 0.47 (mouse) and 0.24 (human). This comes from SCODE producing an almost fully dense matrix that contains every sparse CellOracle edge. Removing weak edges (|w| < 0.01) drops mouse Jaccard to 0.14 and sign agreement to 0.38.

**Note:** For the full metric tables, top-K overlap curves, weight distributions, threshold sweeps and the most shared and most discrepant edges, see the evaluation notebook:

**[`eval/compare_celloracle_scode.ipynb`](eval/compare_celloracle_scode.ipynb)**

## Repository layout

```
methods/
  scode/        scode.py (SCODE implementation) + human.ipynb, mouse.ipynb
  celloracle/   human.ipynb, mouse.ipynb
eval/
  eval.py       Frobenius distance, Jaccard, sign concordance, overlap / top-K overlap
  compare_celloracle_scode.ipynb
outputs/        {species}_{celloracle,scode}_grn.csv: inferred GRNs read by the eval notebook
```

To reproduce the results:

1. **Install dependencies** (tested with Python 3.10 / `celloracle_env`):
   ```bash
   pip install -r requirements.txt
   ```
2. **Generate the inferred GRNs (`outputs/`):** Run `methods/scode/mouse.ipynb`, `methods/scode/human.ipynb`, `methods/celloracle/mouse.ipynb`, and `methods/celloracle/human.ipynb`. Each notebook automatically downloads the required scRNA-seq datasets (`load_Paul2015_data()`, `scv.datasets.bonemarrow()`) and CellOracle base GRNs, and writes `{species}_{celloracle,scode}_grn.csv` to `outputs/`.
3. **TRRUST v2 validation data (`eval/cache/`):** Section 10 of `eval/compare_celloracle_scode.ipynb` automatically downloads the TRRUST v2 reference tables into `eval/cache/`. If your network or SSL setup blocks Python's download, fetch them manually:
   ```bash
   mkdir -p eval/cache
   curl -sSL https://www.grnpedia.org/trrust/data/trrust_rawdata.mouse.tsv -o eval/cache/trrust_rawdata.mouse.tsv
   curl -sSL https://www.grnpedia.org/trrust/data/trrust_rawdata.human.tsv -o eval/cache/trrust_rawdata.human.tsv
   ```
4. **Run the evaluation:** Open `eval/compare_celloracle_scode.ipynb`, set `SPECIES = "mouse"` or `"human"` in the configuration cell, and run all cells.

*(Downloaded scRNA-seq/base-GRN data and `eval/cache/` TSVs are gitignored; precomputed GRN CSVs are kept in `outputs/`.)*

## References

1. Matsumoto H, Kiryu H, Furusawa C, Ko MSH, Ko SBH, Gouda N, Hayashi T, Nikaido I. **SCODE: an efficient regulatory network inference algorithm from single-cell RNA-Seq during differentiation.** *Bioinformatics* 33(15):2314–2321 (2017). [doi:10.1093/bioinformatics/btx194](https://doi.org/10.1093/bioinformatics/btx194)
2. Kamimoto K, Stringa B, Hoffmann CM, Jindal K, Solnica-Krezel L, Morris SA. **Dissecting cell identity via network inference and in silico gene perturbation.** *Nature* 614:742–751 (2023). [doi:10.1038/s41586-022-05688-9](https://doi.org/10.1038/s41586-022-05688-9)
3. Paul F, Arkin Y, Giladi A, et al. **Transcriptional heterogeneity and lineage commitment in myeloid progenitors.** *Cell* 163(7):1663–1677 (2015). [doi:10.1016/j.cell.2015.11.013](https://doi.org/10.1016/j.cell.2015.11.013)
4. Setty M, Kiseliovas V, Levine J, Gayoso A, Mazutis L, Pe'er D. **Characterization of cell fate probabilities in single-cell data with Palantir.** *Nature Biotechnology* 37:451–460 (2019). [doi:10.1038/s41587-019-0068-4](https://doi.org/10.1038/s41587-019-0068-4)
