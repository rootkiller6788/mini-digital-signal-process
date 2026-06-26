import os
base = r"F:
ano-everything\mini-electronic-info. mini-digital-signal-process\mini-wavelet-transform"

def w(rel, content):
    full = os.path.join(base, rel)
    os.makedirs(os.path.dirname(full), exist_ok=True)
    with open(full, "w") as f:
        f.write(content)
    with open(full) as f:
        print(f"  {rel}: {len(f.readlines())} lines")

print("Creating source files...")
