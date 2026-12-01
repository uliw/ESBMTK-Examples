- [LOSCAR Model](#orgabc213c)


<a id="orgabc213c"></a>

# LOSCAR Model

This directory contains the ESBMTK implementation of [Zeebe (2012)&rsquo;s LOSCAR model](https://doi.org/10.5194/gmd-5-149-2012).

-   `loscar.py` is the modern (pre-industrial) model definition.
-   `loscar_comparison.py` uses `loscar.py` to compare the results to the original loscar model.
-   `ze_diag.py` contains some helper routines to post-process the model results.
-   `LOSCAR_sheets.xlsx` contains worksheets describing model configuration information used to initialize the model.
