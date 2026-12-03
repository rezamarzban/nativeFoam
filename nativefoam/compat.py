"""Small file helpers shared by the writers."""
import os

xrange = range


def makedirs(path):
    os.makedirs(path, exist_ok=True)


def write_text(path, text):
    """Write ASCII text with LF line endings on every platform."""
    with open(path, "wb") as f:
        f.write(text.encode("ascii", "replace"))


def read_text(path):
    with open(path, "r") as f:
        return f.read()
