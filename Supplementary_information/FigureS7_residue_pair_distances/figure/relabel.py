# Text relabelling applied by ms_style.py at save time (MS_RELABEL): whole-text matches (EXACT), then substrings (SUB).
EXACT = {
    'second shell': 'extended shell',
    '12 Å, past the\n9.8 Å second peak': '12 Å, past the\n9.8 Å peak',
}
SUB = [
    ('ΔΔG', 'ΔΔ$G$'),
    ('Cα', 'C$_{\\alpha}$'),
    ('Cβ', 'C$_{\\beta}$'),
    ('Pearson r', 'Pearson $r$'),
    ('Per-domain r ', 'Per-domain $r$ '),
    ('first-shell r,', 'first-shell $r$,'),
    ('r×100', '$r$×100'),
]
