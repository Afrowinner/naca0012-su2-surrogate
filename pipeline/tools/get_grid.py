"""Download NASA's 897x257 NACA 0012 grid (SU2 format) into pipeline/grids/.

The grid comes from the SU2 TestCases repository; it is NASA TMR's grid converted to SU2 format.
Usage: python pipeline/tools/get_grid.py
"""
import os
import urllib.request

URL = "https://raw.githubusercontent.com/su2code/TestCases/master/rans/naca0012/n0012_897-257.su2"
DEST = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "grids", "n0012_897-257.su2")

if os.path.exists(DEST):
    print("Already there:", DEST)
else:
    os.makedirs(os.path.dirname(DEST), exist_ok=True)
    print("Downloading (about 21 MB) ...")
    urllib.request.urlretrieve(URL, DEST)
    print("Saved:", DEST)
print("For the 449x129 grid: python pipeline/tools/coarsen.py", DEST,
      DEST.replace("897-257", "449-129"), "897 257")
