"""The simulation scenarios as the paper letters them.

The paper letters its seventeen scenarios A to Q in the order of its design table, which groups
them by the condition each examines, so that the letters run consecutively within every group.
The simulation code keys them differently, and the seeds, the saved results and the replicate
files are all tied to those keys, so the keys cannot change:

* `simulation/simulate_linked_reward.py` keys its nine scenarios A, B, C, D, E, F, G, I, J (H is
  the patient-count sweep);
* `simulation/simulate_extensions.py` keys its eight scenarios by name (NL, HILL, LATCH_*, DEP*,
  SUP*, SUPNL*, TR*, TH*), one key per configuration.

This module holds the correspondence once, and the tables and figures print the paper's letters
through it.
"""

#: the groups of the design table, in its order, with the paper letters of each
GROUPS = [
    ("Transport conditions hold", ["A", "B", "C", "D", "E"]),
    ("Overshoot dependence and non-annunciation", ["F", "G", "H", "I", "J"]),
    ("Alarm stream and linkage simulated", ["K"]),
    ("Baseline support incomplete", ["L", "M", "N"]),
    ("Reward transport fails", ["O", "P", "Q"]),
]

#: key of simulate_linked_reward.py -> paper letter
PAPER_LETTER = {"A": "A", "G": "B", "D": "C", "B": "F", "C": "G", "I": "H", "J": "I", "E": "L", "F": "O"}

#: the keys of simulate_linked_reward.py in the paper's order
PAPER_ORDER = ["A", "G", "D", "B", "C", "I", "J", "E", "F"]

#: short names as the paper prints them (the sparse scenario is named after the one it copies)
SHORT_NAME = {"A": "Transport holds", "G": "Stronger patient dependence", "D": "Pooled-cell heterogeneity",
              "B": "Overshoot and composition shift", "C": "Sparse feature cells",
              "I": "Duration-dependent zero inflation", "J": "Feature-dependent zero inflation",
              "E": "Incomplete support", "F": "Reward transport fails"}

#: scenario family of simulate_extensions.py -> paper letter
EXT_LETTER = {"NL": "D", "DEP": "E", "HILL": "J", "LATCH": "K", "SUP": "M", "SUPNL": "N", "TR": "P", "TH": "Q"}

#: the three hold times of the simulated alarm stream are lettered K1, K2 and K3
_LATCH_INDEX = {"LATCH_LO": "1", "LATCH_MID": "2", "LATCH_HI": "3"}


def paper(key):
    """The paper letter of a key of simulate_linked_reward.py."""
    return PAPER_LETTER[key]


def ext_family(key):
    """The scenario family of a key of simulate_extensions.py: SUP60 -> SUP, DEP015_n600 -> DEP."""
    for fam in sorted(EXT_LETTER, key=len, reverse=True):
        if key.startswith(fam):
            return fam
    raise KeyError(key)


def ext_paper(key):
    """The paper letter of a key of simulate_extensions.py: NL -> D, LATCH_MID -> K2, SUP60 -> M."""
    fam = ext_family(key)
    if fam == "LATCH":
        return EXT_LETTER[fam] + _LATCH_INDEX[key]
    return EXT_LETTER[fam]


def letters(keys):
    """Paper letters of several keys of simulate_linked_reward.py, in the paper's order, as 'A, B and C'."""
    ls = sorted(PAPER_LETTER[k] for k in keys)
    return ls[0] if len(ls) == 1 else ", ".join(ls[:-1]) + " and " + ls[-1]


def group_of(letter):
    """The title of the design-table group a paper letter (K1 counts as K) belongs to."""
    for title, ls in GROUPS:
        if letter[0] in ls:
            return title
    raise KeyError(letter)
