"""Mutation-limited design and per-round annealing (InterOpt v0.2.0).

Pure functions, no heavy dependencies, so they can be used by the design step, by the
round-to-round bundle writer and by tests.
"""
import numpy as np


def sample_mutation_number(max_mut, current_iter, min_mut=1, iterations=20,
                           alpha_start=1.0, alpha_end=-1.0):
    """
    Draw how many interface residues a batch of designs may change.

    The number n in [min_mut, max_mut] is drawn with probability proportional to n**alpha.
    alpha moves linearly from alpha_start (early rounds: large n favoured) to alpha_end
    (late rounds: small n favoured) over `iterations` rounds and stays at alpha_end afterwards.

    Returns (n, {n: probability}).
    """
    max_mut = int(max_mut)
    min_mut = max(1, min(int(min_mut), max_mut))     # never an empty range
    if max_mut < 1:
        raise ValueError("max_mut must be at least 1")

    span = max(int(iterations) - 1, 1)
    progress = min(max(current_iter / span, 0.0), 1.0)
    alpha = alpha_start + (alpha_end - alpha_start) * progress

    numbers = np.arange(min_mut, max_mut + 1)
    weights = numbers ** alpha
    probs = weights / weights.sum()
    probs_dict = {int(m): float(p) for m, p in zip(numbers, probs)}

    return int(np.random.choice(numbers, p=probs)), probs_dict


def next_mpnn_temperature(t, decay, floor=0.1):
    """ProteinMPNN temperature for the next round. decay == 1 leaves it unchanged; the floor
    only stops a decaying value, it never raises a value that is already below it."""
    t, decay = float(t), float(decay)
    nxt = t * decay
    return max(nxt, min(floor, t)) if decay < 1 else nxt


def next_max_mutations(max_mutations, decay, min_mutations=1):
    """Mutation cap for the next round (rounded), never below min_mutations unless it started below."""
    current = int(max_mutations)
    nxt = int(round(current * float(decay)))
    return max(nxt, min(int(min_mutations), current)) if float(decay) < 1 else nxt
