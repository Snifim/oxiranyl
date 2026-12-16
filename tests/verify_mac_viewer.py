"""Check --check-070 or --check-071 app captures in a fresh folder, without desktop access."""
from pathlib import Path
import sys


def read_frame(path):
    magic, dimensions, limit, data = path.read_bytes().split(b"\n", 3)
    width, height = map(int, dimensions.split())
    if magic != b"P6" or limit != b"255" or len(data) != width*height*3:
        raise ValueError("Invalid app capture")
    return width, height, data


def gold_pixels(path):
    width, height, data = read_frame(path)
    count = 0
    for y in range(height*32//100, height*85//100):
        row = data[(y*width+width//5)*3:(y*width+width*7//10)*3]
        count += sum(r>115 and r>g*1.22 and g>b*1.35 for r,g,b in zip(row[::3],row[1::3],row[2::3]))
    return count


def check_layers(folder):
    def changes(first, second):
        w, h, a = read_frame(folder / (first + ".ppm"))
        width, height, b = read_frame(folder / (second + ".ppm"))
        if (width, height) != (w, h):
            raise ValueError("Comparison frames must have the same size")
        # Sample the model only, excluding the inspector, toolbar and timing label.
        pixels = [i for y in range(h*32//100, h*85//100, 6)
                  for i in range((y*w+w//5)*3, (y*w+w*7//10)*3, 18)]
        changed = sum(any(abs(a[i+k]-b[i+k]) > 6 for k in range(3)) for i in pixels)
        fraction = changed / len(pixels)
        print(f"{first} vs {second} changed {fraction:.2%} of sampled pixels")
        return fraction

    if changes("combined", "surface") < .01:
        raise ValueError("Ribbons did not alter the combined view")
    if changes("combined", "returned") > .002:
        raise ValueError("Both → Surface → Both changed the model")
    for name in ("cut", "slab"):
        if changes(name, name + "-open") < .02:
            raise ValueError(f"Missing {name} fill")
    if changes("cut", "slab") < .02:
        raise ValueError("Slice and cutaway look the same")
    if changes("transparent", "transparent-open") > .002:
        raise ValueError("Invisible surface still has a cut face")
    if gold_pixels(folder / "transparent.ppm") < 100:
        raise ValueError("Missing ligand in transparent slice")
    read_frame(folder / "compact.ppm")


def main(folder):
    if (folder / "combined.ppm").exists():
        return check_layers(folder)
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
