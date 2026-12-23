import math

import pytest
import sympy as sp
from qbee import *
from qbee.polynomialization import EquationSystem
from qbee.experimental import polynomialize_and_quadratize_pde
from functools import partial


def test_polynomialize_list_input():
    x, y, u = functions("x, y, u", real=True)
    p, k = parameters("p, k")
    res = polynomialize([
        (x, sp.sin(k * x + u)),
        (y, p * sp.cos(y))
    ])
    assert len(res) > 2


def test_polynomialize_EquationSystem_input():
    x, y, u = sp.symbols("x, y, u")
    p, k = sp.symbols("p, k")
    system = EquationSystem({
        x: sp.sin(k * x + u),
        y: p * sp.cos(y)
    }, [p, k], [u])
    res = polynomialize(system)
    assert len(res) > 2


def test_polynomialize_and_quadratize_list_input():
    x, y, u = functions("x, y, u", real=True)  # Identical to sympy.symbols
    p, k = parameters("p, k")
    res = polynomialize_and_quadratize([
        (x, sp.sin(k * x + u) * y),
        (y, p * sp.cos(y))
    ], input_der_orders={u: 1})
    assert res is not None


def test_polynomialize_and_quadratize_EquationSystem_input():
    x, y, u = sp.symbols("x, y, u")
    p, k = sp.symbols("p, k")
    system = EquationSystem({
        x: sp.sin(k * x + u) * y,
        y: p * sp.cos(y)
    }, [p, k], [u])
    res = polynomialize_and_quadratize(system, input_der_orders={u: 1})
    assert res is not None


def test_polynomialize_and_quadratize_on_already_polynomial_system():
    x, y = functions("x, y")
    res = polynomialize_and_quadratize([
        (x, y ** 5),
        (y, x ** 5)
    ])
    assert res is not None


def test_already_quadratized_system():
    x, y = functions("x, y")
    res = polynomialize_and_quadratize([
        (x, y ** 2),
        (y, x ** 2)
    ])
    assert res.new_vars_count == 0


@pytest.mark.parametrize("calc_upper_bound", [False, True])
def test_bound_for_return(calc_upper_bound):
    x, y = functions("x, y")
    system = [(x, y ** 3), (y, x ** 3)]
    optimal = quadratize(system, calc_upper_bound=calc_upper_bound)
    first = quadratize(system, calc_upper_bound=calc_upper_bound, bound_for_return=math.inf)
    bounded = quadratize(system, calc_upper_bound=calc_upper_bound, bound_for_return=optimal.new_vars_count)
    assert first is not None and first.quadratization.is_quadratized()
    assert first.new_vars_count >= optimal.new_vars_count
    assert bounded is not None and bounded.new_vars_count == optimal.new_vars_count
    assert quadratize(system, calc_upper_bound=calc_upper_bound,
                      bound_for_return=optimal.new_vars_count - 1) is None


@pytest.mark.parametrize("bound", [math.inf, 1])
def test_bound_returns_preliminary_quadratization(monkeypatch, bound):
    from qbee.quadratization import BranchAndBound

    original_quadratize = BranchAndBound.quadratize
    searches = []

    def track_search(algo):
        searches.append(algo._retain_above_bound)
        return original_quadratize(algo)

    monkeypatch.setattr(BranchAndBound, "quadratize", track_search)
    x = functions("x")
    result = quadratize([(x, x ** 3)], calc_upper_bound=True, bound_for_return=bound)
    assert result is not None and result.new_vars_count == 1
    assert searches == [True]


def test_bound_searches_main_when_preliminary_finds_nothing(monkeypatch):
    import importlib
    quad = importlib.import_module("qbee.quadratization")

    searches = []
    original_quadratize = quad.BranchAndBound.quadratize

    def track_search(algo):
        searches.append(algo._retain_above_bound)
        return original_quadratize(algo)

    monkeypatch.setattr(quad.BranchAndBound, "quadratize", track_search)
    monkeypatch.setattr(quad, "pruning_by_domination", lambda *_args, **_kwargs: True)
    x = functions("x")
    result = quadratize([(x, x ** 3)], bound_for_return=1)
    assert result is not None and result.new_vars_count == 1
    assert searches == [True, False]


def test_bound_searches_main_when_preliminary_result_is_too_large(monkeypatch):
    from qbee.quadratization import BranchAndBound

    original_quadratize = BranchAndBound.quadratize
    searches = []

    def track_search(algo):
        result = original_quadratize(algo)
        searches.append((algo._retain_above_bound, result.num_introduced_vars))
        return result

    monkeypatch.setattr(BranchAndBound, "quadratize", track_search)
    x = functions("x")
    assert quadratize([(x, x ** 3)], bound_for_return=0) is None
    assert searches == [(True, 1), (False, math.inf)]


@pytest.mark.parametrize(("bound", "expected", "expected_visited"), [
    (2, 2, [3, 2]),
    (0, 1, [3, 2, 1]),
])
def test_preliminary_search_retains_nonqualifying_results(monkeypatch, bound, expected, expected_visited):
    from qbee.quadratization import BranchAndBound, PolynomialSystem
    visited = []

    class Leaf:
        def __init__(self, count):
            self.count = count

        def is_quadratized(self):
            visited.append(self.count)
            return True

        def new_vars_count(self):
            return self.count

    _, a = sp.ring("a", sp.QQ)
    algo = BranchAndBound(PolynomialSystem([a ** 3]), bound_for_return=bound)
    monkeypatch.setattr(BranchAndBound, "next_gen", lambda *_: [Leaf(3), Leaf(2), Leaf(1)])
    result = algo.domination_upper_bound()
    assert result.num_introduced_vars == expected
    assert algo.preliminary_upper_bound == expected + 1
    assert visited == expected_visited


@pytest.mark.parametrize(("bound", "expected", "expected_visited"), [
    (None, 1, [3, 2, 1]),
    (math.inf, 3, [3]),
    (2, 2, [3, 2]),
    (0, math.inf, []),
])
def test_bound_stops_at_first_matching_quadratization(monkeypatch, bound, expected, expected_visited):
    from qbee.quadratization import BranchAndBound, PolynomialSystem
    visited = []

    class Leaf:
        def __init__(self, count):
            self.count = count

        def is_quadratized(self):
            visited.append(self.count)
            return True

        def new_vars_count(self):
            return self.count

    _, a = sp.ring("a", sp.QQ)
    algo = BranchAndBound(PolynomialSystem([a ** 3]), bound_for_return=bound)
    monkeypatch.setattr(algo, "next_gen", lambda _: [Leaf(3), Leaf(2), Leaf(1)])
    result = algo.quadratize()
    assert result.num_introduced_vars == expected
    assert visited == expected_visited


def test_first_quadratization_with_inputs():
    from examples import generate_cardiovascular_respiratory
    system = generate_cardiovascular_respiratory(gas_exchange=False)   # 11 states, 5 inputs; about 4 s
    res = quadratize(system, input_free=True, calc_upper_bound=False, bound_for_return=math.inf)
    assert res is not None and res.quadratization.is_quadratized()
    assert res.nodes_traversed < 200                                    # 87: the search stopped early


def test_bound_for_return_repeated_searches():
    from qbee.quadratization import BranchAndBound, PolynomialSystem, pruning_by_best_nvars
    _, a, b = sp.ring("a, b", sp.QQ)
    algo = BranchAndBound(PolynomialSystem([b ** 3, a ** 3]), None, default_generation, default_scoring,
                          [pruning_by_best_nvars], bound_for_return=math.inf)
    first = algo.quadratize().num_introduced_vars
    assert algo.quadratize().num_introduced_vars == first


def test_bound_counts_polynomialization_variables():
    x = functions("x")
    system = [(x, sp.exp(x))]
    result = polynomialize_and_quadratize(system, bound_for_return=math.inf)
    assert result is not None and result.new_vars_count > 0
    assert polynomialize_and_quadratize(system, bound_for_return=result.new_vars_count - 1) is None
    bounded = polynomialize_and_quadratize(system, bound_for_return=result.new_vars_count)
    assert bounded is not None and bounded.new_vars_count <= result.new_vars_count


def test_zero_bound_accepts_already_quadratized_system():
    x = functions("x")
    result = quadratize([(x, x ** 2)], bound_for_return=0)
    assert result is not None and result.new_vars_count == 0


@pytest.mark.parametrize("bound", [-1, -math.inf, math.nan, "1"])
def test_invalid_return_bound(bound):
    x = functions("x")
    with pytest.raises(ValueError, match="bound_for_return"):
        quadratize([(x, x ** 2)], bound_for_return=bound)
