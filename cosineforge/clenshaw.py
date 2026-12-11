"""Evaluate a Chebyshev series via the backward recurrence."""


def evaluate(coefficients, coordinate):
    next_term = following = 0.0
    for coefficient in reversed(coefficients[1:]):
        current = coefficient + 2 * coordinate * next_term - following
        following, next_term = next_term, current
    return coefficients[0] + coordinate * next_term - following
