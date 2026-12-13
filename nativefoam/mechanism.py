"""Chemistry data in OpenFOAM format (species / reactions / thermo files).

A mechanism is three text files exactly as OpenFOAM-8 reads them
(``constant/foam/{species,reactions,thermo}.foam`` in the detonationFoam
tutorial).  nativeFoam ships ``NH3-33`` (copied from that tutorial) and can

* load a custom set of three files (``mechanism = dict(species=..., reactions=...,
  thermo=...)``),
* keep only a subset of the species (``species = [...]``): reactions that
  involve a removed species are dropped and the third-body efficiency lists
  are shortened.  The result is a *sub-mechanism*; whether it is chemically
  adequate for the case at hand is the user's decision.
"""
import os
import re

from . import NativeFoamError

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "mechanisms")


# ----------------------------------------------------------------- text tools
def _strip_comments(text):
    text = re.sub(r"/\*.*?\*/", "", text, flags=re.S)
    return re.sub(r"//[^\n]*", "", text)


def _blocks(text):
    """Top-level 'name { ... }' blocks of an OpenFOAM dictionary body.

    Returns (list of (name, inner text), remainder text outside the blocks).
    """
    out, rest = [], []
    i, n = 0, len(text)
    last = 0
    while i < n:
        j = text.find("{", i)
        if j < 0:
            break
        m = re.search(r"([^\s{};()]+)\s*$", text[last:j])
        if not m:
            raise NativeFoamError("mechanism file: '{' without a name")
        name = m.group(1)
        rest.append(text[last:last + m.start(1)])
        depth, k = 1, j + 1
        while k < n and depth:
            if text[k] == "{":
                depth += 1
            elif text[k] == "}":
                depth -= 1
            k += 1
        if depth:
            raise NativeFoamError("mechanism file: unbalanced braces after '%s'" % name)
        out.append((name, text[j + 1:k - 1]))
        i = last = k
    rest.append(text[last:])
    return out, "".join(rest)


_TERM = re.compile(r"^\s*(?:[0-9.]+\s*)?([A-Za-z][^\s^]*?)(?:\^[0-9.eE+-]+)?\s*$")


def reaction_species(equation):
    """Species names of a reaction string such as 'H + O2 = O + OH'."""
    names = []
    for side in equation.split("="):
        for term in side.split("+"):
            m = _TERM.match(term)
            if not m:
                raise NativeFoamError("cannot read species in reaction '%s'" % equation)
            names.append(m.group(1))
    return names


_EFF = re.compile(r"coeffs\s+(\d+)\s*\(\s*((?:\(\s*\S+\s+\S+\s*\)\s*)*)\)\s*;")
_PAIR = re.compile(r"\(\s*(\S+)\s+(\S+)\s*\)")


def _prune_efficiencies(block, keep):
    def repl(m):
        pairs = [p for p in _PAIR.findall(m.group(2)) if p[0] in keep]
        body = "\n".join("(%s %s)" % p for p in pairs)
        return "coeffs\n%d\n(\n%s\n)\n;" % (len(pairs), body)
    return _EFF.sub(repl, block)


# ----------------------------------------------------------------- mechanism
class Mechanism(object):
    def __init__(self, species, reactions_text, thermo_blocks, label):
        self.label = label
        self.species = species                 # ordered list of names
        self.reactions_text = reactions_text   # body of reactions.foam
        self.thermo = dict(thermo_blocks)      # name -> block text
        self.n_reactions = len(_blocks(self._reaction_body())[0])
        self.notes = []
        self._mw = {}
        self._elements = {}
        for name in species:
            if name not in self.thermo:
                raise NativeFoamError("species '%s' has no entry in the thermo file" % name)
            blk = self.thermo[name]
            m = re.search(r"molWeight\s+([-+0-9.eE]+)\s*;", blk)
            if not m:
                raise NativeFoamError("species '%s': no molWeight in the thermo file" % name)
            self._mw[name] = float(m.group(1))
            el = {}
            em = re.search(r"elements\s*\{([^}]*)\}", blk)
            if em:
                for e, c in re.findall(r"(\w+)\s+([0-9.]+)\s*;", em.group(1)):
                    el[e.upper()] = float(c)
            self._elements[name] = el

    def _reaction_body(self):
        blocks, _ = _blocks(self.reactions_text)
        for name, inner in blocks:
            if name == "reactions":
                return inner
        raise NativeFoamError("reactions file: no 'reactions { ... }' block")

    # ---- queries
    def molar_mass(self, name):
        return self._mw[name]

    def elements(self, name):
        return self._elements[name]

    # ---- pruning
    def subset(self, keep):
        keep_set = set(keep)
        unknown = [s for s in keep if s not in self.species]
        if unknown:
            raise NativeFoamError("species %s are not in mechanism %s (it has: %s)"
                                  % (", ".join(unknown), self.label, " ".join(self.species)))
        species = [s for s in self.species if s in keep_set]   # keep mechanism order
        body = self._reaction_body()
        blocks, _ = _blocks(body)
        kept = []
        for name, inner in blocks:
            m = re.search(r'reaction\s+"([^"]+)"\s*;', inner)
            if not m:
                raise NativeFoamError("reaction '%s' has no reaction string" % name)
            if all(s in keep_set for s in reaction_species(m.group(1))):
                kept.append((name, _prune_efficiencies(inner, keep_set)))
        text = "reactions\n{\n" + "".join("    %s\n    {%s}\n" % (n, b) for n, b in kept) + "}\n"
        # keep the Tlow/Thigh lines that follow the reactions block
        _, outside = _blocks(self.reactions_text)
        text += outside.strip() + "\n" if outside.strip() else ""
        sub = Mechanism(species, text, [(s, self.thermo[s]) for s in species],
                        "%s (%d of %d species)" % (self.label, len(species), len(self.species)))
        sub.notes = ["mechanism %s: %d species, %d of %d reactions kept"
                     % (self.label, len(species), len(kept), self.n_reactions)]
        if not kept:
            raise NativeFoamError("no reaction of mechanism %s involves only the chosen species"
                                  % self.label)
        return sub

    # ---- composition
    def mass_fractions(self, mole):
        """{species: mole fraction} -> {species: mass fraction} (normalised)."""
        for s in mole:
            if s not in self.species:
                raise NativeFoamError("composition species '%s' is not in the mechanism (%s)"
                                      % (s, " ".join(self.species)))
        tot = sum(mole.values())
        if tot <= 0:
            raise NativeFoamError("composition must sum to a positive number")
        m = dict((s, x / tot * self._mw[s]) for s, x in mole.items() if x > 0)
        mt = sum(m.values())
        return dict((s, v / mt) for s, v in m.items())

    def stoich_o2(self, fuel):
        """Moles of O2 to burn one mole of the fuel mixture to CO2, H2O, N2."""
        need = 0.0
        for s, x in fuel.items():
            el = self._elements.get(s)
            if el is None:
                raise NativeFoamError("fuel species '%s' is not in the mechanism" % s)
            need += x * (el.get("C", 0.0) + el.get("H", 0.0) / 4.0 - el.get("O", 0.0) / 2.0)
        tot = sum(fuel.values())
        return need / tot


def from_phi(mech, phi, fuel, oxidizer):
    """Mole fractions for equivalence ratio phi (fuel/oxidizer are mole dicts)."""
    if phi <= 0:
        raise NativeFoamError("'phi' must be > 0")
    o2 = oxidizer.get("O2", 0.0)
    if o2 <= 0:
        raise NativeFoamError("'oxidizer' must contain O2 (e.g. dict(O2=1, N2=3.76))")
    ft = float(sum(fuel.values()))
    need = mech.stoich_o2(fuel)
    if need <= 0:
        raise NativeFoamError("the fuel needs no oxygen (check 'fuel')")
    n_o2 = need / phi                  # per mole of fuel mixture
    x = dict((s, v / ft) for s, v in fuel.items())
    for s, v in oxidizer.items():
        x[s] = x.get(s, 0.0) + n_o2 * v / o2
    return x


# ----------------------------------------------------------------- loading
def _read(path):
    if not os.path.isfile(path):
        raise NativeFoamError("mechanism file not found: %s" % path)
    with open(path, "r") as f:
        return f.read().replace("\r\n", "\n").replace("\r", "\n")


def _parse(species_txt, reactions_txt, thermo_txt, label):
    sp = _strip_comments(species_txt)
    m = re.search(r"species\s+(\d+)\s*\(([^)]*)\)\s*;", sp)
    if not m:
        raise NativeFoamError("%s: species file must contain 'species N ( ... );'" % label)
    species = m.group(2).split()
    if len(species) != int(m.group(1)):
        raise NativeFoamError("%s: species count %s does not match the %d names listed"
                              % (label, m.group(1), len(species)))
    th, _ = _blocks(_strip_comments(thermo_txt))
    return Mechanism(species, _strip_comments(reactions_txt), th, label)


def builtin_names():
    return sorted(d for d in os.listdir(DATA) if os.path.isdir(os.path.join(DATA, d)))


def load(spec, base_dir="."):
    """spec: built-in name, or dict(species=path, reactions=path, thermo=path)."""
    if isinstance(spec, str):
        d = os.path.join(DATA, spec)
        if not os.path.isdir(d):
            raise NativeFoamError("unknown mechanism '%s'. Built-in: %s. Or give "
                                  "dict(species=..., reactions=..., thermo=...)"
                                  % (spec, ", ".join(builtin_names())))
        label = spec
        files = [os.path.join(d, n + ".foam") for n in ("species", "reactions", "thermo")]
    elif isinstance(spec, dict) and set(spec) == set(("species", "reactions", "thermo")):
        label = "user"
        files = [os.path.join(base_dir, spec[k]) for k in ("species", "reactions", "thermo")]
    else:
        raise NativeFoamError("'mechanism' must be a name or dict(species=..., reactions=..., thermo=...)")
    texts = [_read(p) for p in files]
    mech = _parse(texts[0], texts[1], texts[2], label)
    mech.raw = texts            # untouched original text, used when nothing is pruned
    return mech
