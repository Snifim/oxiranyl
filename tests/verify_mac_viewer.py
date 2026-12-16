"""Check the fixed --check-070 Metal captures in a fresh folder, without desktop access."""
from pathlib import Path
import sys


def gold_pixels(path):
    magic, dimensions, limit, data = path.read_bytes().split(b"\n", 3)
    width, height = map(int, dimensions.split())
    if magic != b"P6" or limit != b"255" or len(data) != width*height*3:
        raise ValueError("Invalid app capture")
    count = 0
    for y in range(height*32//100, height*85//100):
        row = data[(y*width+width//5)*3:(y*width+width*7//10)*3]
        count += sum(r>115 and r>g*1.22 and g>b*1.35 for r,g,b in zip(row[::3],row[1::3],row[2::3]))
    return count


def main(folder):
    views = ["dashboard","opaque","clear","both","slice","contacts","light","thermal","external"]
    for name in views:
        if (folder/(name+".ppm")).stat().st_size < 10000:
            raise ValueError("Empty capture")
    opaque, clear = (gold_pixels(folder/(k+".ppm")) for k in ("opaque","clear"))
    print(f"Visible gold pixels, opaque {opaque}, clear {clear}")
    if clear < 100 or opaque >= clear*.8:
        raise ValueError("Expected substantial occlusion of the same 1IEP ligand at full opacity")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
