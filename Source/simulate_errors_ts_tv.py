"""
Error simulation with a transition/transversion bias for substitutions.

This module is a copy of simulate_errors.py (same error rates, positions, and
interface) with these differences:
    1. Substitutions depend on the original base: the transition partner
       (A <-> G, C <-> T) is twice as likely as each of the two transversion
       partners (purine <-> pyrimidine), e.g. A -> G 50 %, A -> C 25 %,
       A -> T 25 %. In simulate_errors.py all three are equally likely.
    2. A new base is drawn at every substituted and inserted position.
       simulate_errors.py draws one base per sequence and reuses it for all
       later substitutions (and insertions) in that sequence.
Inserted bases are still chosen uniformly from A, C, G, and T.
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


_FLOAT_DEFAULT_SUBSTITUTION_RATE = 0.0238
_FLOAT_DEFAULT_DELETION_RATE = 0.0082
_FLOAT_DEFAULT_INSERTION_RATE = 0.0039

# Relative weights of the substitute bases. Each base has one transition
# partner (purine <-> purine, pyrimidine <-> pyrimidine) and two transversion
# partners (purine <-> pyrimidine)
_FLOAT_TRANSITION_WEIGHT = 2.0
_FLOAT_TRANSVERSION_WEIGHT = 1.0
_DICT_TRANSITION_PARTNER = {"A": "G", "G": "A", "C": "T", "T": "C"}
_LIST_BASES = ["A", "C", "G", "T"]


def _dict_build_substitution_table():
    """
    Build {original base: (list of substitute bases, list of their weights)}
    from the transition and transversion weights.
    """
    dict_table = {}
    for string_original in _LIST_BASES:
        list_targets = [b for b in _LIST_BASES if b != string_original]
        list_weights = [
            _FLOAT_TRANSITION_WEIGHT
            if string_target == _DICT_TRANSITION_PARTNER[string_original]
            else _FLOAT_TRANSVERSION_WEIGHT
            for string_target in list_targets
        ]
        dict_table[string_original] = (list_targets, list_weights)
    return dict_table


_DICT_SUBSTITUTION_TABLE = _dict_build_substitution_table()


def string_choose_substitute(string_original_base):
    """
    string_choose_substitute draws the base that replaces string_original_base
    in a substitution, with transitions twice as likely as each transversion.

    Args:
        string_original_base (string): The base being substituted.

    Returns:
        string: The new base, always different from the original one. For a
        base other than A, C, G, or T, one of A, C, G, T is chosen uniformly.
    """
    string_key = string_original_base.upper()
    if string_key not in _DICT_SUBSTITUTION_TABLE:
        return random.choice(_LIST_BASES)
    list_targets, list_weights = _DICT_SUBSTITUTION_TABLE[string_key]
    return random.choices(list_targets, weights=list_weights, k=1)[0]


def dict_initialize_probabilities(float_multiplier):
    """
    dict_initialize_probabilities initializes the probabilities of deletions,
    substitutions, and insertions according to the provided multiplier.

    Args:
        float_multiplier (float): Multiplier increases or decreases
        probability of each error happening by its value. If it is higher than
        1 then it increases the chances of errors happening. If it is less than
        1 but greater than 0, then it decreases the error probabilites. If it
        is 0, then no errors are simulated.

    Returns:
        dict: A dictionary containig the probability of each error happening.
    """
    dict_error_probabilities = None
    (float_substitution_rate, float_deletion_rate, float_insertion_rate) = (
        float_multiplier
        * np.array([
            _FLOAT_DEFAULT_SUBSTITUTION_RATE,
            _FLOAT_DEFAULT_DELETION_RATE,
            _FLOAT_DEFAULT_INSERTION_RATE,
        ])
    )

    dict_error_probabilities = {
        "Substitutions": float_substitution_rate,
        "Deletions": float_deletion_rate,
        "Insertions": float_insertion_rate,
    }

    return dict_error_probabilities


def string_simulate_substitution(
    string_original, list_positions, string_base=None
):
    """
    string_simulate_substitution introduces substitutions in the parsed DNA
    sequences on the parsed positions.

    Args:
        string_original (string): An unmodified DNA sequence.
        list_positions (list): A list containing positions where substitution
        should happen.
        string_base (string, optional): If given, this base is put at every
        position. Otherwise a new base is drawn for each position with
        string_choose_substitute (transition bias).

    Returns:
        string: The modified (degraded) DNA sequence.
    """
    string_modified = deepcopy(string_original)
    for int_position in list_positions:
        if string_base:
            string_new_base = string_base
        else:
            # Changed from simulate_errors.py: drawn for every position, and
            # transitions are twice as likely as each transversion
            string_new_base = string_choose_substitute(
                string_original[int_position]
            )
        string_modified = (
            string_modified[:int_position]
            + string_new_base
            + string_modified[int_position + 1 :]
        )
    return string_modified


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


def string_modify_sequence(
    string_original, list_positions_sub, list_positions_ins, list_positions_del
):
    """
    string_modify_sequence takes a DNA sequence and applies errors on specified
    positions within the sequences. It returns the degraded DNA sequence.

    Args:
        string_original (string): An unmodified DNA sequence.
        list_positions_sub (list): A list containing the positions where
        substitution should happen.
        list_positions_ins (list): A list containing the positions where
        insertion should happen.
        list_positions_del (list): A list containing the positions where
        deletion should happen.

    Returns:
        string: The modified (degraded) DNA sequence.
    """
    string_modified = deepcopy(string_original)
    if list_positions_sub:
        string_modified = string_simulate_substitution(
            string_modified, list_positions_sub
        )
    if list_positions_ins:
        string_modified = string_simulate_insertion(
            string_modified, list_positions_ins
        )
    if list_positions_del:
        string_modified = string_simulate_deletion(
            string_modified, list_positions_del
        )
    return string_modified


def list_modify_sequences(
    list_seqs, int_number_of_subs, int_number_of_dels, int_number_of_ins
):
    """
    list_modify_sequences takes a list of sequences, calculates random
    positions where errors will occur, and introduces errors on those
    positions. Some sequences might change, and some might not. It returns a
    list of modified sequences.

    Args:
        list_seqs (list): A list of DNA sequences.
        int_number_of_subs (int): A number of substitutions.
        int_number_of_dels (int): A number of deletions.
        int_number_of_ins (int): A number of insertions.

    Returns:
        list: A list of modified (degraded) DNA sequences.
    """

    int_total_number_of_nucleotides = sum([
        len(string_seq) for string_seq in list_seqs
    ])

    numpy_all_positions_subs = np.random.choice(
        int_total_number_of_nucleotides, int_number_of_subs, replace=False
    )
    numpy_all_positions_ins = np.random.choice(
        int_total_number_of_nucleotides, int_number_of_ins, replace=False
    )
    numpy_all_positions_dels = np.random.choice(
        int_total_number_of_nucleotides, int_number_of_dels, replace=False
    )

    list_modified_seqs = []
    int_current_low = 0
    int_current_high = 0
    for string_seq in list_seqs:
        int_one_seq_len = len(string_seq)
        int_current_high += int_one_seq_len

        list_positions_sub = [
            int_num - int_current_low - 1
            for int_num in numpy_all_positions_subs
            if (int_current_high >= int_num > int_current_low)
        ]
        list_positions_ins = [
            int_num - int_current_low - 1
            for int_num in numpy_all_positions_ins
            if (int_current_high >= int_num > int_current_low)
        ]
        list_positions_del = [
            int_num - int_current_low - 1
            for int_num in numpy_all_positions_dels
            if (int_current_high >= int_num > int_current_low)
        ]

        list_modified_seqs.append(
            string_modify_sequence(
                string_seq,
                list_positions_sub,
                list_positions_ins,
                list_positions_del,
            )
        )

        int_current_low = int_current_high

    return list_modified_seqs


def tuple_simulate_errors(list_encoded_sequences, float_multiplier=0):
    """
    tuple_simulate_errors takes a list of DNA sequences and an error multiplier
    and returns a list of degraded sequences with the base error ratio

    Args:
        list_encoded_sequences (list): This list contains string elements where
        each string is a DNA sequences
        float_multiplier (float, optional): Multiplier increases or decreases
        probability of each error happening by its value. If it is higher than
        1 then it increases the chances of errors happening. If it is less than
        1 but greater than 0, then it decreases the error probabilites. If it
        is 0, then no errors are simulated. Defaults to 0.

    Returns:
        tuple: The first element of a tuple is a list of degraded sequences,
        while the second element is the base error ratio.
    """

    dict_error_probabilities = dict_initialize_probabilities(float_multiplier)
    dict_results = {}
    dict_results["Total_number_of_nucleotides"] = sum(
        len(string_sequence.strip())
        for string_sequence in list_encoded_sequences
    )

    dict_results["Number_of_substitutions"] = int(
        dict_error_probabilities["Substitutions"]
        * dict_results["Total_number_of_nucleotides"]
    )
    dict_results["Number_of_deletions"] = int(
        dict_error_probabilities["Deletions"]
        * dict_results["Total_number_of_nucleotides"]
    )
    dict_results["Number_of_insertions"] = int(
        dict_error_probabilities["Insertions"]
        * dict_results["Total_number_of_nucleotides"]
    )

    dict_results["Total_number_of_errors"] = sum([
        dict_results["Number_of_substitutions"],
        dict_results["Number_of_deletions"],
        dict_results["Number_of_insertions"],
    ])

    dict_results["Base_error_ratio"] = (
        dict_results["Total_number_of_errors"]
        / dict_results["Total_number_of_nucleotides"]
    )

    list_modified_seqs = list_modify_sequences(
        list_encoded_sequences,
        dict_results["Number_of_substitutions"],
        dict_results["Number_of_deletions"],
        dict_results["Number_of_insertions"],
    )
    # print(dict_results)

    return list_modified_seqs, dict_results
