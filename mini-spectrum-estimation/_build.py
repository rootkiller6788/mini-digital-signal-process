import os, math
BASE = os.getcwd()
def w(subdir, name, lines):
    path = os.path.join(BASE, subdir, name)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, chr(119)) as f:
        f.write(chr(10).join(lines) + chr(10))
    print(str(len(lines)) + chr(32) + name)
    return len(lines)
total = 0
