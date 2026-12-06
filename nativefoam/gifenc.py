"""Minimal GIF89a writer (palette images, LZW, looping animation).  Standard library only."""
import struct

from . import NativeFoamError


def lzw_encode(data, min_code_size=8):
    """GIF LZW compression of a bytes-like object of palette indices -> packed bytes."""
    clear = 1 << min_code_size
    eoi = clear + 1
    out = bytearray()
    state = {"buf": 0, "bits": 0}

    def emit(code, size):
        state["buf"] |= code << state["bits"]
        state["bits"] += size
        while state["bits"] >= 8:
            out.append(state["buf"] & 0xFF)
            state["buf"] >>= 8
            state["bits"] -= 8
    code_size = min_code_size + 1
    next_code = eoi + 1
    table = {}
    emit(clear, code_size)
    if len(data) == 0:
        emit(eoi, code_size)
        if state["bits"]:
            out.append(state["buf"] & 0xFF)
        return bytes(out)
    prefix = data[0]
    for byte in data[1:]:
        key = (prefix << 8) | byte
        code = table.get(key)
        if code is not None:
            prefix = code
            continue
        emit(prefix, code_size)
        if next_code < 4096:
            table[key] = next_code
            next_code += 1
            if next_code > (1 << code_size) and code_size < 12:
                code_size += 1
        else:
            emit(clear, code_size)
            table.clear()
            code_size = min_code_size + 1
            next_code = eoi + 1
        prefix = byte
    emit(prefix, code_size)
    emit(eoi, code_size)
    if state["bits"]:
        out.append(state["buf"] & 0xFF)
    return bytes(out)


def _blocks(payload):
    out = bytearray()
    for i in range(0, len(payload), 255):
        chunk = payload[i:i + 255]
        out.append(len(chunk))
        out += chunk
    out.append(0)
    return bytes(out)


def write_gif(path, frames, width, height, palette, delays, loop=0):
    """frames: list of bytes (width*height palette indices); palette: <=256 (r,g,b);
    delays: per-frame delay in 1/100 s (list or one int); loop: 0 = forever."""
    if not frames:
        raise NativeFoamError("no frames to write")
    if width > 65535 or height > 65535:
        raise NativeFoamError("image too large for a GIF")
    pal = list(palette) + [(0, 0, 0)] * (256 - len(palette))
    if isinstance(delays, int):
        delays = [delays] * len(frames)
    with open(path, "wb") as f:
        f.write(b"GIF89a")
        f.write(struct.pack("<HHBBB", width, height, 0xF7, 0, 0))
        f.write(bytes(c for rgb in pal for c in rgb))
        f.write(b"\x21\xFF\x0BNETSCAPE2.0\x03\x01" + struct.pack("<H", loop) + b"\x00")
        for fr, d in zip(frames, delays):
            if len(fr) != width * height:
                raise NativeFoamError("frame has %d pixels, expected %d" % (len(fr), width * height))
            f.write(b"\x21\xF9\x04\x04" + struct.pack("<H", max(1, int(d))) + b"\x00\x00")
            f.write(b"\x2C" + struct.pack("<HHHHB", 0, 0, width, height, 0))
            f.write(b"\x08" + _blocks(lzw_encode(fr, 8)))
        f.write(b"\x3B")
