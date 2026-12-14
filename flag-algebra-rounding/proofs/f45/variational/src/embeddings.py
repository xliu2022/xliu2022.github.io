from independent import *
BASE_FILE=ROOT.parent/'prior/source/base45.txt'
def base():
    return [[int(v) for v in s] for s in BASE_FILE.read_text().splitlines()[1:]]
