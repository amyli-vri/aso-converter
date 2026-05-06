"""
ASO Nomenclature Converter: IDT <-> Synoligo
Supports: PS backbone, 2'-MOE, 2'-OMe, LNA (Affinity Plus), 5-methylcytosine,
          2'-Fluoro RNA, inverted T

Sequence direction: 5'->3' throughout

IDT modification codes verified against IDT All Mods catalog:
  https://www.idtdna.com/site/catalog/Modifications/GetAllMods

Synoligo modification codes verified against Synoligo Base Nomenclature spec.

Hard-fail modifications (no IDT ordering code exists):
  (cetN)    constrained ethyl
  (FANA-N)  2'-fluoro arabinose
  (GNA-N)   (S)-GNA
  (TNA-N)   threose nucleic acid
  (UNA-N)   unlocked nucleic acid
  (PMO-N)   phosphorodiamidate morpholino
  (Inv-A/C/G) inverted non-T bases (IDT only stocks /3InvdT/ and /5InvddT/)
  ^         covalent post-synthesis linkage
"""

import re
from dataclasses import dataclass, field
from typing import List, Optional, Tuple


# ---------------------------------------------------------------------------
# Exceptions
# ---------------------------------------------------------------------------

class ConversionError(ValueError):
    """Raised when a sequence contains a modification with no IDT equivalent."""
    pass


# ---------------------------------------------------------------------------
# Canonical internal representation
# ---------------------------------------------------------------------------

@dataclass
class ASOToken:
    """A single nucleotide unit with all modification metadata."""
    base: str                        # A, C, G, T, U (uppercase)
    sugar: str = "DNA"               # DNA | OMe | MOE | LNA | RNA | Fluoro | Inv
    methylated: bool = False         # 5-methylcytosine on C
    ps_after: bool = False           # phosphorothioate linkage AFTER this residue
    _pos_hint: Optional[str] = field(default=None, repr=False)  # 5prime | internal | 3prime

    def __post_init__(self):
        self.base = self.base.upper()

    @property
    def is_5mc(self):
        return self.base == "C" and self.methylated


# ---------------------------------------------------------------------------
# IDT TOKENIZER
# ---------------------------------------------------------------------------
# Verified IDT codes (IDT All Mods catalog + ASO ordering guide):
#
#   Plain DNA:            A C G T
#   PS linkage:           * (after residue)
#   5mC (5' end):         /5Me-dC/
#   5mC (internal):       /iMe-dC/
#   5mC (3' end):         /3Me-dC/
#   2'-OMe:               mA mC mG mT mU
#   2'-MOE (5'):          /52MOErA/ /52MOErC/ /52MOErG/ /52MOErT/
#   2'-MOE (internal):    /i2MOErA/ /i2MOErC/ /i2MOErG/ /i2MOErT/
#   2'-MOE (3'):          /32MOErA/ /32MOErC/ /32MOErG/ /32MOErT/
#   LNA (Affinity Plus):  +A +C +G +T
#   RNA:                  rA rC rG rU
#   2'-Fluoro (5'):       /52FA/ /52FC/ /52FG/ /52FU/
#   2'-Fluoro (internal): /i2FA/ /i2FC/ /i2FG/ /i2FU/
#   2'-Fluoro (3'):       /32FA/ /32FC/ /32FG/ /32FU/
#   Inverted T (5' end):  /5InvddT/
#   Inverted T (3' end):  /3InvdT/

IDT_5MEDC_RE  = re.compile(r'/(?:5Me-dC|iMe-dC|3Me-dC)/', re.IGNORECASE)
IDT_MOE_RE    = re.compile(r'/([5i3])2MOEr([ACGTacgt])/',  re.IGNORECASE)
IDT_FLUORO_RE = re.compile(r'/([5i3])2F([ACGUacgu])/',     re.IGNORECASE)
IDT_INVT_RE   = re.compile(r'/(?:5InvddT|3InvdT)/',        re.IGNORECASE)
IDT_OMe_RE    = re.compile(r'm([ACGTUacgtu])')
IDT_LNA_RE    = re.compile(r'\+([ACGTacgt])')
IDT_RNA_RE    = re.compile(r'r([ACGUacgu])')


def tokenize_idt(seq: str) -> Tuple[List[ASOToken], List[str]]:
    """
    Parse an IDT-format ASO sequence string into a list of ASOTokens.
    Returns (tokens, warnings).
    """
    tokens: List[ASOToken] = []
    warnings: List[str] = []
    i = 0
    seq = seq.strip()

    while i < len(seq):
        if seq[i].isspace():
            i += 1
            continue

        # /5Me-dC/, /iMe-dC/, /3Me-dC/  — 5-methylcytosine
        m = IDT_5MEDC_RE.match(seq, i)
        if m:
            code = m.group(0).lower()
            pos = '5prime' if '5me' in code else ('3prime' if '3me' in code else 'internal')
            tokens.append(ASOToken(base="C", sugar="DNA", methylated=True, _pos_hint=pos))
            i = m.end()
            continue

        # /5InvddT/, /3InvdT/  — inverted T
        m = IDT_INVT_RE.match(seq, i)
        if m:
            code = m.group(0).lower()
            pos = '5prime' if '5inv' in code else '3prime'
            tokens.append(ASOToken(base="T", sugar="Inv", _pos_hint=pos))
            i = m.end()
            continue

        # /52MOErX/, /i2MOErX/, /32MOErX/  — 2'-MOE
        # Note: IDT's MOE-C phosphoramidite is 5-methylcytosine; /i2MOErC/ = 5Me-moeC
        m = IDT_MOE_RE.match(seq, i)
        if m:
            pos_map = {'5': '5prime', 'i': 'internal', '3': '3prime'}
            base = m.group(2).upper()
            tokens.append(ASOToken(
                base=base,
                sugar="MOE",
                methylated=(base == "C"),   # MOE-C is always 5-methylcytosine at IDT
                _pos_hint=pos_map[m.group(1).lower()]
            ))
            i = m.end()
            continue

        # /52FX/, /i2FX/, /32FX/  — 2'-Fluoro
        m = IDT_FLUORO_RE.match(seq, i)
        if m:
            pos_map = {'5': '5prime', 'i': 'internal', '3': '3prime'}
            tokens.append(ASOToken(
                base=m.group(2).upper(),
                sugar="Fluoro",
                _pos_hint=pos_map[m.group(1).lower()]
            ))
            i = m.end()
            continue

        # mX  — 2'-OMe (check before plain base)
        m = IDT_OMe_RE.match(seq, i)
        if m:
            tokens.append(ASOToken(base=m.group(1).upper(), sugar="OMe"))
            i = m.end()
            continue

        # +X  — LNA / Affinity Plus
        m = IDT_LNA_RE.match(seq, i)
        if m:
            tokens.append(ASOToken(base=m.group(1).upper(), sugar="LNA"))
            i = m.end()
            continue

        # rX  — RNA (check before plain base)
        m = IDT_RNA_RE.match(seq, i)
        if m:
            tokens.append(ASOToken(base=m.group(1).upper(), sugar="RNA"))
            i = m.end()
            continue

        # *  — PS linkage
        if seq[i] == '*':
            if tokens:
                tokens[-1].ps_after = True
            else:
                warnings.append("PS linkage (*) found before any nucleotide — ignored.")
            i += 1
            continue

        # Plain DNA base
        if seq[i].upper() in "ACGT":
            tokens.append(ASOToken(base=seq[i].upper(), sugar="DNA"))
            i += 1
            continue

        # Unknown /code/ block — consume entire /.../ as a unit
        if seq[i] == '/':
            end = seq.find('/', i + 1)
            if end != -1:
                warnings.append(f"Unrecognized IDT code: {seq[i:end+1]} — skipped.")
                i = end + 1
            else:
                warnings.append(f"Unmatched '/' at position {i} — skipped.")
                i += 1
            continue

        warnings.append(f"Unrecognized character at position {i}: '{seq[i]}' — skipped.")
        i += 1

    return tokens, warnings


# ---------------------------------------------------------------------------
# SYNOLIGO TOKENIZER
# ---------------------------------------------------------------------------
# Synoligo Base Nomenclature spec:
#   N:        DNA
#   rN:       RNA
#   fN:       2'-Fluoro RNA
#   mN:       2'-O-Methyl RNA
#   (moeN):   2'-O-Methoxyethyl RNA (2'-MOE)
#   (LNA-N):  Locked RNA
#   (cetN):   constrained ethyl        — NO IDT equivalent → ConversionError
#   (FANA-N): 2'F arabinose            — NO IDT equivalent → ConversionError
#   (GNA-N):  (S) GNA                  — NO IDT equivalent → ConversionError
#   (TNA-N):  TNA                      — NO IDT equivalent → ConversionError
#   (UNA-N):  UNA                      — NO IDT equivalent → ConversionError
#   (PMO-N):  PMO                      — NO IDT equivalent → ConversionError
#   (Inv-T):  inverted T               — IDT: /5InvddT/ or /3InvdT/
#   (Inv-N):  inverted non-T           — NO IDT equivalent → ConversionError
#   *:        phosphorothioate
#   ^:        covalent linkage         — NO IDT equivalent → ConversionError

SYNO_PAREN_RE  = re.compile(r'\(([^)]+)\)')
SYNO_OMe_RE    = re.compile(r'm([ACGTUacgtu])')
SYNO_FLUORO_RE = re.compile(r'f([ACGUacgu])', re.IGNORECASE)
SYNO_RNA_RE    = re.compile(r'r([ACGUacgu])', re.IGNORECASE)

# Modifications with no IDT equivalent — maps prefix → human-readable reason
_NO_IDT = {
    "CET":  "(cetN) — constrained ethyl (cEt) has no IDT ordering code.",
    "FANA": "(FANA-N) — 2'-fluoro arabinose (FANA) has no IDT ordering code.",
    "GNA":  "(GNA-N) — (S)-GNA has no IDT ordering code.",
    "TNA":  "(TNA-N) — threose nucleic acid (TNA) has no IDT ordering code.",
    "UNA":  "(UNA-N) — unlocked nucleic acid (UNA) has no IDT ordering code.",
    "PMO":  "(PMO-N) — phosphorodiamidate morpholino (PMO) has no IDT ordering code.",
}


def tokenize_synoligo(seq: str, strict: bool = True) -> Tuple[List[ASOToken], List[str]]:
    """
    Parse a Synoligo-format ASO sequence string into a list of ASOTokens.
    Returns (tokens, warnings).
    If strict=True (default), raises ConversionError for modifications with no IDT equivalent.
    """
    tokens: List[ASOToken] = []
    warnings: List[str] = []
    i = 0
    seq = seq.strip()

    while i < len(seq):
        if seq[i].isspace():
            i += 1
            continue

        # Parenthesized code
        m = SYNO_PAREN_RE.match(seq, i)
        if m:
            code = m.group(1).strip()
            tok = _parse_synoligo_paren_code(code, warnings, strict=strict)
            if tok:
                tokens.append(tok)
            i = m.end()
            continue

        # ^ covalent linkage — hard fail
        if seq[i] == '^':
            msg = "'^' (covalent linkage) has no IDT ordering equivalent and cannot be converted."
            if strict:
                raise ConversionError(msg)
            warnings.append(msg + " — skipped.")
            i += 1
            continue

        # * PS linkage
        if seq[i] == '*':
            if tokens:
                tokens[-1].ps_after = True
            else:
                warnings.append("PS linkage (*) found before any nucleotide — ignored.")
            i += 1
            continue

        # fX  — 2'-Fluoro (check before plain base)
        m = SYNO_FLUORO_RE.match(seq, i)
        if m:
            tokens.append(ASOToken(base=m.group(1).upper(), sugar="Fluoro"))
            i = m.end()
            continue

        # mX  — 2'-OMe (check before plain base)
        m = SYNO_OMe_RE.match(seq, i)
        if m:
            tokens.append(ASOToken(base=m.group(1).upper(), sugar="OMe"))
            i = m.end()
            continue

        # rX  — RNA (check before plain base)
        m = SYNO_RNA_RE.match(seq, i)
        if m:
            tokens.append(ASOToken(base=m.group(1).upper(), sugar="RNA"))
            i = m.end()
            continue

        # Plain DNA base
        if seq[i].upper() in "ACGT":
            tokens.append(ASOToken(base=seq[i].upper(), sugar="DNA"))
            i += 1
            continue

        warnings.append(f"Unrecognized character at position {i}: '{seq[i]}' — skipped.")
        i += 1

    return tokens, warnings


def _parse_synoligo_paren_code(
    code: str, warnings: List[str], strict: bool = True
) -> Optional[ASOToken]:
    """Interpret a Synoligo parenthesized modification code."""
    cu = code.upper()

    # 5Me-dC
    if cu == "5ME-DC":
        return ASOToken(base="C", sugar="DNA", methylated=True)

    # 5Me-LNA-C
    if cu == "5ME-LNA-C":
        return ASOToken(base="C", sugar="LNA", methylated=True)

    # 5Me-moeC
    if cu == "5ME-MOEC":
        return ASOToken(base="C", sugar="MOE", methylated=True)

    # LNA-X
    m = re.match(r'^LNA-([ACGT])$', cu)
    if m:
        return ASOToken(base=m.group(1), sugar="LNA")

    # moeX
    m = re.match(r'^MOE([ACGTU])$', cu)
    if m:
        return ASOToken(base=m.group(1), sugar="MOE")

    # Inv-X — inverted base
    m = re.match(r'^INV-([ACGT])$', cu)
    if m:
        base = m.group(1)
        if base != "T":
            msg = (
                f"(Inv-{base}) — IDT only stocks inverted T (/3InvdT/, /5InvddT/). "
                f"Inverted {base} has no IDT ordering code."
            )
            if strict:
                raise ConversionError(msg)
            warnings.append(msg + " — skipped.")
            return None
        return ASOToken(base="T", sugar="Inv")

    # Hard-fail types — no IDT equivalent
    for prefix, reason in _NO_IDT.items():
        if cu.startswith(prefix):
            if strict:
                raise ConversionError(reason)
            warnings.append(reason + " — skipped.")
            return None

    warnings.append(f"Unrecognized Synoligo code: ({code}) — skipped.")
    return None


# ---------------------------------------------------------------------------
# RENDERERS
# ---------------------------------------------------------------------------

def render_idt(tokens: List[ASOToken], strict: bool = True) -> str:
    """Render canonical tokens as an IDT sequence string."""
    parts = []
    n = len(tokens)

    for idx, tok in enumerate(tokens):
        is_first = (idx == 0)
        is_last  = (idx == n - 1)

        # Determine positional prefix (5/i/3) from hint, then fall back to index
        hint = tok._pos_hint
        if hint == '5prime':
            prefix = "5"
        elif hint == '3prime':
            prefix = "3"
        elif hint == 'internal':
            prefix = "i"
        else:
            prefix = "5" if is_first else ("3" if is_last else "i")

        if tok.sugar == "DNA":
            if tok.methylated and tok.base == "C":
                # Use positional 5mC code
                if prefix == "5":
                    parts.append("/5Me-dC/")
                elif prefix == "3":
                    parts.append("/3Me-dC/")
                else:
                    parts.append("/iMe-dC/")
            else:
                parts.append(tok.base)

        elif tok.sugar == "OMe":
            parts.append(f"m{tok.base}")

        elif tok.sugar == "MOE":
            parts.append(f"/{prefix}2MOEr{tok.base}/")

        elif tok.sugar == "Fluoro":
            # IDT 2'-Fluoro: A, C, G, U (no T — RNA context)
            base = "U" if tok.base == "T" else tok.base
            parts.append(f"/{prefix}2F{base}/")

        elif tok.sugar == "LNA":
            parts.append(f"+{tok.base}")

        elif tok.sugar == "RNA":
            parts.append(f"r{tok.base}")

        elif tok.sugar == "Inv":
            if tok.base != "T":
                msg = f"Inverted {tok.base} has no IDT ordering code."
                if strict:
                    raise ConversionError(msg)
                parts.append(tok.base)
            else:
                # /5InvddT/ at 5' end, /3InvdT/ everywhere else
                parts.append("/5InvddT/" if is_first else "/3InvdT/")

        else:
            parts.append(tok.base)

        if tok.ps_after:
            parts.append("*")

    return "".join(parts)


def render_synoligo(tokens: List[ASOToken]) -> str:
    """Render canonical tokens as a Synoligo sequence string."""
    parts = []

    for tok in tokens:
        if tok.sugar == "DNA":
            parts.append("(5Me-dC)" if (tok.methylated and tok.base == "C") else tok.base)

        elif tok.sugar == "OMe":
            parts.append(f"m{tok.base}")

        elif tok.sugar == "MOE":
            parts.append("(5Me-moeC)" if (tok.methylated and tok.base == "C") else f"(moe{tok.base})")

        elif tok.sugar == "Fluoro":
            parts.append(f"f{tok.base}")

        elif tok.sugar == "LNA":
            parts.append("(5Me-LNA-C)" if (tok.methylated and tok.base == "C") else f"(LNA-{tok.base})")

        elif tok.sugar == "RNA":
            parts.append(f"r{tok.base}")

        elif tok.sugar == "Inv":
            parts.append(f"(Inv-{tok.base})")

        else:
            parts.append(tok.base)

        if tok.ps_after:
            parts.append("*")

    return "".join(parts)


# ---------------------------------------------------------------------------
# PUBLIC API
# ---------------------------------------------------------------------------

def idt_to_synoligo(seq: str) -> Tuple[str, List[str]]:
    """Convert an IDT ASO sequence string to Synoligo format."""
    tokens, warnings = tokenize_idt(seq)
    result = render_synoligo(tokens)
    return result, warnings


def synoligo_to_idt(seq: str) -> Tuple[str, List[str]]:
    """
    Convert a Synoligo ASO sequence string to IDT format.
    Raises ConversionError if the sequence contains modifications with no IDT equivalent.
    """
    tokens, warnings = tokenize_synoligo(seq, strict=True)
    result = render_idt(tokens, strict=True)
    return result, warnings


def get_token_table(seq: str, source: str) -> Tuple[List[dict], List[str]]:
    """Parse a sequence and return a list of dicts describing each residue."""
    if source.upper() == "IDT":
        tokens, warnings = tokenize_idt(seq)
    else:
        tokens, warnings = tokenize_synoligo(seq, strict=False)

    rows = []
    for i, tok in enumerate(tokens):
        rows.append({
            "Position": i + 1,
            "Base":     tok.base,
            "Sugar/Mod": tok.sugar,
            "5mC":      "✓" if tok.methylated else "",
            "PS after": "✓" if tok.ps_after else "",
        })
    return rows, warnings


def validate_roundtrip(seq: str, source: str) -> dict:
    """Convert seq to the other format and back. Returns match status and any error."""
    error = None
    converted = ""
    roundtrip = ""
    w1, w2 = [], []
    try:
        if source.upper() == "IDT":
            converted, w1 = idt_to_synoligo(seq)
            roundtrip, w2 = synoligo_to_idt(converted)
        else:
            converted, w1 = synoligo_to_idt(seq)
            roundtrip, w2 = idt_to_synoligo(converted)
    except ConversionError as e:
        error = str(e)

    orig_norm = seq.strip().replace(" ", "")
    rt_norm   = roundtrip.strip().replace(" ", "")

    return {
        "original":  seq,
        "converted": converted,
        "roundtrip": roundtrip,
        "match":     (orig_norm == rt_norm) and error is None,
        "error":     error,
        "warnings":  w1 + w2,
    }
