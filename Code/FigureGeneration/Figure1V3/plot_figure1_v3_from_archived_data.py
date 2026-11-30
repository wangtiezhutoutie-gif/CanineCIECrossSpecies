from pathlib import Path
import os
import cv2
import tifffile
from figure1_v3_core import candidate_a, OUT, TEMP

candidate_a(outdir=OUT, stem="Figure1_Final_V3_reproduced", final_exports=True)

def png_to_tiff(png: Path, tiff: Path, dpi: int) -> None:
    array = cv2.imread(str(png), cv2.IMREAD_COLOR)
    if array is None:
        raise RuntimeError(f"Could not read {png}")
    array = cv2.cvtColor(array, cv2.COLOR_BGR2RGB)
    tifffile.imwrite(tiff, array, photometric="rgb", compression="zlib",
                     resolution=(dpi, dpi), resolutionunit="INCH",
                     metadata={"axes": "YXS", "Software": "Matplotlib + tifffile"})

png_to_tiff(OUT / "Figure1_Final_V3_reproduced_Preview.png",
            OUT / "Figure1_Final_V3_reproduced_300dpi.tiff", 300)
png_to_tiff(TEMP / "Figure1_Final_V3_reproduced_600dpi.png",
            OUT / "Figure1_Final_V3_reproduced_600dpi.tiff", 600)
print(OUT)
