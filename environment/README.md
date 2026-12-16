# Software and scope

The verification run used 64-bit Windows, CPython 3.12.16 and R 4.5.3. The original review check also ran with CPython 3.12.14. The exact NumPy, pandas and SciPy versions for the numerical checks are pinned in [requirements.txt](requirements.txt). The OCT replay uses base R. Install R separately and put Rscript on PATH or pass its absolute path.

For a clean Windows PowerShell session at the checkout root:

```powershell
py -3.12 -m venv ../geometry-env
& ../geometry-env/Scripts/python.exe -m pip install -r environment/requirements.txt
& ../geometry-env/Scripts/python.exe -B workflow/verify.py
Rscript --vanilla environment/check.R
```

Use this environment's Python for the review command in the main README. Assertions must remain enabled. The Python and R check commands were tested with the listed packages already installed. Installation from a new network environment was not tested.

## Additional modules

- Local rendering used Matplotlib 3.11.1 and Pillow 13.0.0 with Arial. The legacy graphics sources additionally use pypdf 6.21.4, lxml 6.1.1, fonttools 4.64.0, Poppler's pdftoppm and locally available fonts. No fonts are redistributed.
- The cell and file-processing paths use openpyxl 3.1.5 and archived optional packages h5py 3.15.1 and pyarrow 20.0.0. Those two optional modules were recorded in the cellular environment and were not installed in the main verification interpreter.
- Core R packages installed at verification include data.table 1.18.4, Matrix 1.7-5, FNN 1.1.4.1, yaml 2.3.12, jsonlite 2.0.0, digest 0.6.39, igraph 2.3.1 and princurve 2.1.6. The R check lists installed versions and checks syntax without running analyses.
- Other archived modules use Rcpp, Seurat, SeuratObject, MASS, RSpectra, GPArotation, psych, ggplot2, patchwork, hdf5r, openxlsx and Bioconductor packages AnnotationDbi and org.Hs.eg.db. Some input readers require gzip on PATH.

```sh
python -m pip install matplotlib==3.11.1 Pillow==13.0.0 pypdf==6.21.4 lxml==6.1.1 fonttools==4.64.0 openpyxl==3.1.5 h5py==3.15.1 pyarrow==20.0.0
```

```r
install.packages(c("data.table","FNN","yaml","jsonlite","digest","igraph","princurve","Matrix","Rcpp","Seurat","SeuratObject","MASS","RSpectra","GPArotation","psych","ggplot2","patchwork","hdf5r","openxlsx","BiocManager"))
BiocManager::install(c("AnnotationDbi","org.Hs.eg.db"))
```

These optional setup commands resolve currently available packages. They are not an exact lock for the original raw analyses. Preserve a UTF-8 locale on Windows so that R can resolve user libraries. Use a short working directory. Numeric reruns of the score audit were single-threaded for BLAS. Hardware minimums, peak memory and full pipeline time have not been measured. No GPU was required for the verified subset.
