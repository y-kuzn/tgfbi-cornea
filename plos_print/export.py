"""Export the three main figures for PLOS."""
from pathlib import Path
from tempfile import TemporaryDirectory
from contextlib import chdir
from io import BytesIO
import runpy
import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager, pyplot as plt
from PIL import Image

root = Path(__file__).resolve().parent
font_manager.findfont("Arial", fallback_to_default=False)
with TemporaryDirectory(dir=root) as tmp, chdir(tmp):
    for i, name in enumerate(["fig3_motif", "fig5_structure", "fig4_burial"], 1):
        runpy.run_path(str(root / (name + ".py")))
        plt.close("all")
        dpi = 450 if i == 2 else 600
        path = root / f"Fig{i}.tif"
        with Image.open(name + ".png") as img:
            buf = BytesIO()
            img.convert('RGB').save(buf, format='TIFF', dpi=(dpi, dpi), compression='tiff_lzw')
            path.write_bytes(buf.getvalue())
        assert path.stat().st_size < 10_000_000
        print(path.name)

