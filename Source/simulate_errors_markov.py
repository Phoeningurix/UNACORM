"""
Error simulation in which errors accumulate over storage time.

Substitutions follow a Markov chain. The matrix P holds the probabilities for
ONE month. Columns are the old base, rows are the new base:

              old A      old C      old G      old T
    new A  [  1 - m      m/4        m/2        m/4   ]
    new C  [  m/4        1 - m      m/4        m/2   ]
    new G  [  m/2        m/4        1 - m      m/4   ]
    new T  [  m/4        m/2        m/4        1 - m ]

m is the probability that a base is substituted within one month. Half of it
goes to the transition partner (A <-> G, C <-> T) and a quarter to each of the
two transversion partners. A transition is therefore twice as likely as EACH
transversion, the same assumption as in simulate_errors_ts_tv.py.

After t months the probabilities are P multiplied by itself t times: P^t. This
includes bases that change twice, or change and later change back.
(This is the discrete form of the Kimura 1980 model with kappa = 2.)

Insertions and deletions cannot be part of P, because P only turns one base
into another. Their number also grows with time, see float_probability_after().

"""

import random
from copy import deepcopy

import numpy as np

__author__ = ["Aleksandar Anžel"]
__copyright__ = ""
__credits__ = ["Aleksandar Anžel", "Marius Welzel", "Chisom Anyabolu"]
__license__ = "GNU General Public License v3.0"
__version__ = "1.0.0"
__maintainer__ = "Aleksandar Anžel"
__email__ = "AnzelA@rki.de"
__status__ = "Stable"


_FLOAT_RAW_RATE_PER_MONTH = 3.17e-7
_FLOAT_SUBSTITUTION_RATE_PER_MONTH = _FLOAT_RAW_RATE_PER_MONTH * 0.84
_FLOAT_DELETION_RATE_PER_MONTH = _FLOAT_RAW_RATE_PER_MONTH * 0.08
_FLOAT_INSERTION_RATE_PER_MONTH = _FLOAT_RAW_RATE_PER_MONTH * 0.08

_FLOAT_TRANSITION_WEIGHT = 2.0
_FLOAT_TRANSVERSION_WEIGHT = 1.0
_DICT_TRANSITION_PARTNER = {"A": "G", "G": "A", "C": "T", "T": "C"}

# Order of the rows and columns of the matrix
_LIST_BASES = ["A", "C", "G", "T"]


def np_build_monthly_matrix(
    float_substitution_rate=_FLOAT_SUBSTITUTION_RATE_PER_MONTH,
):
    """
    np_build_monthly_matrix builds P, the substitution matrix for one month.

    Args:
        float_substitution_rate (float): Probability that a base is
        substituted within one month (m in the description above).

    Returns:
        np.array: 4x4 matrix. P[new, old] is the probability that the base
        "old" is the base "new" one month later. Every column sums to 1.
    """
    float_weight_sum = (
        _FLOAT_TRANSITION_WEIGHT + 2 * _FLOAT_TRANSVERSION_WEIGHT
    )
    np_matrix = np.zeros((4, 4))
    for int_old, string_old in enumerate(_LIST_BASES):
        for int_new, string_new in enumerate(_LIST_BASES):
            if string_new == string_old:
                np_matrix[int_new, int_old] = 1 - float_substitution_rate
            elif string_new == _DICT_TRANSITION_PARTNER[string_old]:
                np_matrix[int_new, int_old] = (
                    float_substitution_rate
                    * _FLOAT_TRANSITION_WEIGHT
                    / float_weight_sum
                )
            else:
                np_matrix[int_new, int_old] = (
                    float_substitution_rate
                    * _FLOAT_TRANSVERSION_WEIGHT
                    / float_weight_sum
                )
    return np_matrix


def np_matrix_after(np_monthly_matrix, int_months):
    """
    np_matrix_after calculates P^t, the probabilities after t months.

    Args:
        np_monthly_matrix (np.array): P, the matrix for one month.
        int_months (int): Number of months t. For 0, nothing changes.

    Returns:
        np.array: P^t, with columns that sum to 1.
    """
    np_matrix = np.linalg.matrix_power(np_monthly_matrix, int_months)
    return np_matrix / np_matrix.sum(axis=0)


def float_probability_after(float_rate_per_month, int_months):
    """
    float_probability_after calculates how likely it is that an insertion or
    deletion has happened at a base after t months: 1 minus the probability
    that it did NOT happen in any of the t months.

    For small rates this is almost rate * months, but it never exceeds 1.
    """
    return 1 - (1 - float_rate_per_month) ** int_months


def dict_initialize_probabilities(int_months):
    """
    dict_initialize_probabilities calculates the expected share of bases hit by
    each error type after the given time.

    Args:
        int_months (int): Number of months in storage. 0 means no errors.

    Returns:
        dict: A dictionary containing the probability of each error happening.
        "Substitutions" is the probability that a base is a DIFFERENT one at
        the end. Bases that changed and then changed back don't count.
    """
    np_matrix = np_matrix_after(np_build_monthly_matrix(), int_months)
    return {
        "Substitutions": float(1 - np_matrix.diagonal().mean()),
        "Deletions": float_probability_after(
            _FLOAT_DELETION_RATE_PER_MONTH, int_months
        ),
        "Insertions": float_probability_after(
            _FLOAT_INSERTION_RATE_PER_MONTH, int_months
        ),
    }


def string_simulate_substitution(string_original, np_matrix):
    """
    string_simulate_substitution lets every base of a sequence change according
    to the matrix P^t.

    For each base, the column of P^t that belongs to it holds the probabilities
    of the four possible new bases. One random number between 0 and 1 picks one
    of them: the four probabilities are laid end to end from 0 to 1, and the
    new base is the one whose section the random number falls into.

    Args:
        string_original (string): An unmodified DNA sequence (upper case).
        np_matrix (np.array): P^t from np_matrix_after().

    Returns:
        tuple: The modified (degraded) DNA sequence, and the number of bases
        that are different from before. Characters other than A, C, G, and T
        are left unchanged.
    """
    np_letters = np.frombuffer("".join(_LIST_BASES).encode(), dtype=np.uint8)
    np_old = np.frombuffer(string_original.encode("ascii"), dtype=np.uint8)
    np_new = np_old.copy()

    # Ends of the four sections, for every old base (column)
    np_section_ends = np.cumsum(np_matrix, axis=0)
    np_random = np.random.random(len(np_old))

    for int_old in range(4):
        np_is_base = np_old == np_letters[int_old]
        np_choice = np.searchsorted(
            np_section_ends[:, int_old], np_random[np_is_base], side="right"
        )
        # min(): protects against a last section end of 0.9999999999999999
        np_new[np_is_base] = np_letters[np.minimum(np_choice, 3)]

    int_changed = int((np_new != np_old).sum())
    return np_new.tobytes().decode("ascii"), int_changed


def string_simulate_insertion(
    string_original, list_positions, string_base=None
):
    """
    string_simulate_insertion introduces insertions in the parsed DNA sequences
    on the parsed positions.

    Args:
        string_original (string): An unmodified DNA sequence.
        list_positions (list): A list containing positions where insertion
        should happen.

    Returns:
        string: The modified (degraded) DNA sequence.
    """
    string_modified = deepcopy(string_original)
    int_shift = 0
    list_positions.sort()
    for int_position in list_positions:
        if string_base:
            string_new_base = string_base
        else:
            # Changed from simulate_errors.py: drawn for every position
            string_new_base = random.choice(_LIST_BASES)
        string_modified = (
            string_modified[: int_position + int_shift]
            + string_new_base
            + string_modified[int_position + int_shift :]
        )
        int_shift += 1
    return string_modified


def string_simulate_deletion(string_original, list_positions):
    """
    string_simulate_deletion introduces deletion in the parsed DNA sequences
    on the parsed positions.

    Args:
        string_original (string): An unmodified DNA sequence.
        list_positions (list): A list containing positions where deletion
        should happen.

    Returns:
        string: The modified (degraded) DNA sequence.
    """
    string_modified = deepcopy(string_original)
    int_shift = 0
    list_positions.sort()
    for int_position in list_positions:
        string_modified = (
            string_modified[: int_position - int_shift]
            + string_modified[int_position - int_shift + 1 :]
        )
        int_shift += 1
    return string_modified


def tuple_modify_sequence(
    string_original, np_matrix, list_positions_ins, list_positions_del
):
    """
    tuple_modify_sequence applies all errors to one DNA sequence:
    substitutions first, then insertions, then deletions.

    Args:
        string_original (string): An unmodified DNA sequence.
        np_matrix (np.array): P^t from np_matrix_after().
        list_positions_ins (list): A list containing the positions where
        insertion should happen.
        list_positions_del (list): A list containing the positions where
        deletion should happen.

    Returns:
        tuple: The modified (degraded) DNA sequence, and the number of
        substituted bases.
    """
    string_modified, int_number_of_subs = string_simulate_substitution(
        string_original, np_matrix
    )
    if list_positions_ins:
        string_modified = string_simulate_insertion(
            string_modified, list_positions_ins
        )
    if list_positions_del:
        string_modified = string_simulate_deletion(
            string_modified, list_positions_del
        )
    return string_modified, int_number_of_subs


def dict_choose_positions(np_sequence_ends, int_number_of_errors):
    """
    dict_choose_positions picks random positions in the whole pool of sequences
    and works out which sequence each of them belongs to.

    Args:
        np_sequence_ends (np.array): Running total of the sequence lengths,
        e.g. [100, 200, 300] for three sequences of length 100.
        int_number_of_errors (int): How many different positions to pick.

    Returns:
        dict: {index of the sequence: [positions within that sequence]}.
        Sequences without an error are not in it.
    """
    np_positions = np.random.choice(
        int(np_sequence_ends[-1]), int_number_of_errors, replace=False
    )
    # E.g. position 250 -> sequence 2, position 50 within it
    np_sequence_index = np.searchsorted(
        np_sequence_ends, np_positions, side="right"
    )
    dict_positions = {}
    for int_position, int_index in zip(
        np_positions.tolist(), np_sequence_index.tolist()
    ):
        int_start = int(np_sequence_ends[int_index - 1]) if int_index else 0
        dict_positions.setdefault(int_index, []).append(
            int_position - int_start
        )
    return dict_positions


def tuple_modify_sequences(
    list_seqs, np_matrix, int_number_of_dels, int_number_of_ins
):
    """
    tuple_modify_sequences applies the errors to all sequences. Insertions and
    deletions are spread randomly over the whole pool. Some sequences might
    change, and some might not.

    Args:
        list_seqs (list): A list of DNA sequences.
        np_matrix (np.array): P^t from np_matrix_after().
        int_number_of_dels (int): A number of deletions.
        int_number_of_ins (int): A number of insertions.

    Returns:
        tuple: A list of modified (degraded) DNA sequences, and the total
        number of substituted bases.
    """
    np_sequence_ends = np.cumsum([len(string_seq) for string_seq in list_seqs])
    dict_positions_ins = dict_choose_positions(
        np_sequence_ends, int_number_of_ins
    )
    dict_positions_del = dict_choose_positions(
        np_sequence_ends, int_number_of_dels
    )

    list_modified_seqs = []
    int_number_of_subs = 0
    for int_index, string_seq in enumerate(list_seqs):
        string_modified, int_subs = tuple_modify_sequence(
            string_seq,
            np_matrix,
            dict_positions_ins.get(int_index, []),
            dict_positions_del.get(int_index, []),
        )
        list_modified_seqs.append(string_modified)
        int_number_of_subs += int_subs

    return list_modified_seqs, int_number_of_subs


def tuple_simulate_errors(list_encoded_sequences, int_months=0):
    """
    tuple_simulate_errors takes a list of DNA sequences and a storage time and
    returns a list of degraded sequences with the base error ratio

    Args:
        list_encoded_sequences (list): This list contains string elements where
        each string is a DNA sequences
        int_months (int, optional): Time in storage in months (years * 12).
        Fractions are rounded to whole months. If it is 0, then no errors are
        simulated. Defaults to 0.

    Returns:
        tuple: The first element of a tuple is a list of degraded sequences,
        while the second element is a dictionary with the number of errors and
        the base error ratio.
    """
    int_months = int(round(int_months))
    if int_months < 0:
        raise ValueError("The storage time can't be negative")

    np_matrix = np_matrix_after(np_build_monthly_matrix(), int_months)
    dict_error_probabilities = dict_initialize_probabilities(int_months)

    dict_results = {}
    dict_results["Total_number_of_nucleotides"] = sum(
        len(string_sequence.strip())
        for string_sequence in list_encoded_sequences
    )
    dict_results["Number_of_deletions"] = int(
        dict_error_probabilities["Deletions"]
        * dict_results["Total_number_of_nucleotides"]
    )
    dict_results["Number_of_insertions"] = int(
        dict_error_probabilities["Insertions"]
        * dict_results["Total_number_of_nucleotides"]
    )

    list_modified_seqs, int_number_of_subs = tuple_modify_sequences(
        list_encoded_sequences,
        np_matrix,
        dict_results["Number_of_deletions"],
        dict_results["Number_of_insertions"],
    )
    # Changed from simulate_errors.py: counted after the simulation
    dict_results["Number_of_substitutions"] = int_number_of_subs

    dict_results["Total_number_of_errors"] = sum([
        dict_results["Number_of_substitutions"],
        dict_results["Number_of_deletions"],
        dict_results["Number_of_insertions"],
    ])

    dict_results["Base_error_ratio"] = (
        dict_results["Total_number_of_errors"]
        / dict_results["Total_number_of_nucleotides"]
    )

    return list_modified_seqs, dict_results
