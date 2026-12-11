"""Account for calls to a deterministic source and reuse coincident nodes."""

from math import isfinite


class BudgetExhausted(RuntimeError):
    pass


class Observations:
    def __init__(self, function, budget):
        if type(budget) is not int or budget < 1:
            raise ValueError("sample budget must be a positive integer")
        self.function = function
        self.budget = budget
        self.used = 0
        self.known = {}

    def require_capacity(self, points):
        missing = set(points).difference(self.known)
        if self.used + len(missing) > self.budget:
            raise BudgetExhausted("insufficient calls for an entire sample grid")
        return missing

    def request(self, points):
        missing = self.require_capacity(points)
        for x in sorted(missing):
            self.used += 1
            value = float(self.function(x))
            if not isfinite(value):
                raise ValueError(f"non-finite observation at {x!r}")
            self.known[x] = value
        return tuple(self.known[x] for x in points)
