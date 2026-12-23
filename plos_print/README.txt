PLOS print layout for Figures 1-3

After the analysis, run from the bundle root:

    python plos_print/export.py

Output: plos_print/Fig1.tif, Fig2.tif and Fig3.tif (600, 450 and 600 dpi).
The print layout uses Arial. Rendering may vary with the font and FreeType build.
The core figure exports in figures/ use the main analysis environment.

The print TIFFs were reproduced on Windows with Arial, Anaconda Python 3.13.5,
Matplotlib 3.10.0 (system FreeType 2.13.3), Pillow 11.1.0, NumPy 2.1.3,
pandas 2.2.3 and SciPy 1.15.3. These versions describe the print step only.
