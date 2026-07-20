"""Small algebraic objects used to build symbolic expressions."""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from math import isqrt, lcm, sqrt
from numbers import Real
from typing import Mapping, TypeAlias


@dataclass(frozen=True)
class _Atom:
    value: str
    is_number: bool = False


@dataclass(frozen=True)
class _Binary:
    operator: str
    left: _Node
    right: _Node


@dataclass(frozen=True)
class _SquareRoot:
    value: _Node
    known_imperfect: bool = False  # 標記此根號項是否已確認無法完全開方


@dataclass(frozen=True)
class _Power:
    base: _Node
    exponent: Real


_Node: TypeAlias = _Atom | _Binary | _SquareRoot | _Power
_Operand: TypeAlias = "Var | Result | Real"

def _get_powers(m: _Normal) -> dict[_Normal, Fraction]:
    """提取單項式中所有非數值因子的次數。"""
    powers: dict[_Normal, Fraction] = {}
    if m[0] == "num":
        pass
    elif m[0] == "mul":
        for factor in m[1:]:
            if factor[0] == "pow":
                powers[factor[1]] = powers.get(factor[1], Fraction(0)) + factor[2]
            else:
                powers[factor] = powers.get(factor, Fraction(0)) + Fraction(1)
    elif m[0] == "pow":
        powers[m[1]] = powers.get(m[1], Fraction(0)) + m[2]
    else:
        powers[m] = powers.get(m, Fraction(0)) + Fraction(1)
    return powers


def _monomial_key(m: _Normal) -> tuple:
    """為單項式建立排序鍵，優先考量總次數（高到低），再依據變數名稱字典序排序。"""
    powers = _get_powers(m)
    total_degree = sum(powers.values())
    sorted_factors = []
    for factor in sorted(powers.keys(), key=repr):
        sorted_factors.append((repr(factor), -powers[factor]))
    return (-total_degree, sorted_factors)


def _to_poly(expr: _Normal) -> dict[_Normal, Fraction]:
    """將正規化的表達式轉換為多項式字典 {單項式: 係數}。"""
    poly: dict[_Normal, Fraction] = {}
    if expr[0] == "add":
        terms = expr[1:]
    else:
        terms = [expr]
        
    for term in terms:
        if term[0] == "num":
            poly[("num", Fraction(1))] = poly.get(("num", Fraction(1)), Fraction(0)) + term[1]
        elif term[0] == "mul":
            coeff = Fraction(1)
            factors = []
            for factor in term[1:]:
                if factor[0] == "num":
                    coeff *= factor[1]
                else:
                    factors.append(factor)
            monomial = _plain_product(factors)
            poly[monomial] = poly.get(monomial, Fraction(0)) + coeff
        else:
            poly[term] = poly.get(term, Fraction(0)) + Fraction(1)
    return {k: v for k, v in poly.items() if v != 0}


def _poly_sqrt(expr: _Normal) -> _Normal | None:
    """使用直視開根算法（長除法變體）計算多項式的平方根。
    
    若無法完全開方，則返回 None。
    """
    poly = _to_poly(expr)
    if not poly:
        return ("num", Fraction(0))
        
    Q: dict[_Normal, Fraction] = {}  # 存放目前的開方商式
    max_iterations = len(poly) + 2
    iterations = 0
    
    while poly and iterations < max_iterations:
        iterations += 1
        # 找出當前餘式中排序最高的首項
        leading_mono = min(poly.keys(), key=_monomial_key)
        leading_coeff = poly[leading_mono]
        
        if not Q:
            # 第一步：直接對首項開根號
            if leading_coeff < 0:
                return None
            num_root = isqrt(leading_coeff.numerator)
            den_root = isqrt(leading_coeff.denominator)
            if num_root * num_root != leading_coeff.numerator or den_root * den_root != leading_coeff.denominator:
                return None
            t_coeff = Fraction(num_root, den_root)
            
            mono_powers = _get_powers(leading_mono)
            t_powers = {}
            for factor, exp in mono_powers.items():
                if exp.denominator != 1 or exp.numerator % 2 != 0:
                    return None
                t_powers[factor] = Fraction(exp.numerator // 2, 1)
                
            t_factors = []
            for factor, exp in t_powers.items():
                if exp == 1:
                    t_factors.append(factor)
                elif exp > 1:
                    t_factors.append(("pow", factor, exp))
            t_mono = _plain_product(t_factors)
            
            Q[t_mono] = t_coeff
            poly[leading_mono] -= t_coeff * t_coeff
            if poly[leading_mono] == 0:
                del poly[leading_mono]
        else:
            # 後續步驟：新項 t = 當前餘式首項 / (2 * Q 的首項)
            Q_leading_mono = min(Q.keys(), key=_monomial_key)
            Q_leading_coeff = Q[Q_leading_mono]
            
            t_coeff = leading_coeff / (2 * Q_leading_coeff)
            
            poly_powers = _get_powers(leading_mono)
            Q_powers = _get_powers(Q_leading_mono)
            
            t_powers = {}
            all_factors = set(poly_powers.keys()) | set(Q_powers.keys())
            for factor in all_factors:
                p_exp = poly_powers.get(factor, Fraction(0))
                q_exp = Q_powers.get(factor, Fraction(0))
                diff = p_exp - q_exp
                if diff < 0:
                    return None  # 無法整除，說明非完全平方
                if diff > 0:
                    t_powers[factor] = diff
                    
            t_factors = []
            for factor, exp in t_powers.items():
                if exp == 1:
                    t_factors.append(factor)
                elif exp > 1:
                    t_factors.append(("pow", factor, exp))
            t_mono = _plain_product(t_factors)
            
            # 計算需減去的式子： 2 * Q * t + t^2
            sub_poly: dict[_Normal, Fraction] = {}
            for q_mono, q_c in Q.items():
                q_mono_powers = _get_powers(q_mono)
                combined_powers = dict(t_powers)
                for f, e in q_mono_powers.items():
                    combined_powers[f] = combined_powers.get(f, Fraction(0)) + e
                
                prod_factors = []
                for f, e in combined_powers.items():
                    if e == 1:
                        prod_factors.append(f)
                    elif e > 1:
                        prod_factors.append(("pow", f, e))
                prod_mono = _plain_product(prod_factors)
                
                sub_poly[prod_mono] = sub_poly.get(prod_mono, Fraction(0)) + 2 * q_c * t_coeff
                
            t2_powers = {}
            for f, e in t_powers.items():
                t2_powers[f] = e * 2
            t2_factors = []
            for f, e in t2_powers.items():
                if e == 1:
                    t2_factors.append(f)
                elif e > 1:
                    t2_factors.append(("pow", f, e))
            t2_mono = _plain_product(t2_factors)
            sub_poly[t2_mono] = sub_poly.get(t2_mono, Fraction(0)) + t_coeff * t_coeff
            
            # 將新項 t 加入商式 Q
            Q[t_mono] = Q.get(t_mono, Fraction(0)) + t_coeff
            if Q[t_mono] == 0:
                del Q[t_mono]
                
            # 從當前餘式中減去 sub_poly
            for sm, sc in sub_poly.items():
                poly[sm] = poly.get(sm, Fraction(0)) - sc
                if poly[sm] == 0:
                    del poly[sm]
                    
    if poly:
        return None  # 若最終餘式不為 0，代表無法完全開方
        
    # 將商式字典 Q 轉回正規化的 _Normal 表達式
    terms = []
    for m, c in Q.items():
        terms.append(_normalize_product([("num", c), m], []))
    return _combine_commutative("+", terms)


def _poly_divmod(A: dict[_Normal, Fraction], B: dict[_Normal, Fraction]) -> tuple[dict[_Normal, Fraction], dict[_Normal, Fraction]]:
    """多元多項式的除法，回傳 (商式 Q, 餘式 R)"""
    if not B:
        raise ZeroDivisionError()
    B_leading_mono = min(B.keys(), key=_monomial_key)
    B_leading_coeff = B[B_leading_mono]
    
    R = dict(A)
    Q: dict[_Normal, Fraction] = {}
    
    while R:
        R_leading_mono = min(R.keys(), key=_monomial_key)
        R_leading_coeff = R[R_leading_mono]
        
        # 檢查 R 的首項是否能被 B 的首項整除
        r_powers = _get_powers(R_leading_mono)
        b_powers = _get_powers(B_leading_mono)
        
        divisible = True
        t_powers = {}
        for var, b_exp in b_powers.items():
            if r_powers.get(var, Fraction(0)) < b_exp:
                divisible = False
                break
        
        if not divisible:
            break
            
        # 計算單項式相除結果 t = R_LT / B_LT
        for var, r_exp in r_powers.items():
            diff = r_exp - b_powers.get(var, Fraction(0))
            if diff > 0:
                t_powers[var] = diff
                
        t_factors = []
        for var, exp in sorted(t_powers.items(), key=repr):
            if exp == 1:
                t_factors.append(var)
            elif exp > 1:
                t_factors.append(("pow", var, exp))
        t_mono = _plain_product(t_factors)
        t_coeff = R_leading_coeff / B_leading_coeff
        
        Q[t_mono] = Q.get(t_mono, Fraction(0)) + t_coeff
        if Q[t_mono] == 0:
            del Q[t_mono]
            
        # 餘式更新：R = R - t * B
        for b_mono, b_coeff in B.items():
            b_mono_powers = _get_powers(b_mono)
            combined_powers = dict(t_powers)
            for f, e in b_mono_powers.items():
                combined_powers[f] = combined_powers.get(f, Fraction(0)) + e
            
            prod_factors = []
            for f, e in sorted(combined_powers.items(), key=repr):
                if e == 1:
                    prod_factors.append(f)
                elif e > 1:
                    prod_factors.append(("pow", f, e))
            prod_mono = _plain_product(prod_factors)
            
            R[prod_mono] = R.get(prod_mono, Fraction(0)) - t_coeff * b_coeff
            if R[prod_mono] == 0:
                del R[prod_mono]
                
    return Q, R


def _poly_gcd(A: dict[_Normal, Fraction], B: dict[_Normal, Fraction]) -> dict[_Normal, Fraction]:
    """使用輾轉相除法計算兩個多項式的最大公因式 (GCD)"""
    A = {k: v for k, v in A.items() if v != 0}
    B = {k: v for k, v in B.items() if v != 0}
    max_steps = 100  # 安全計數器，防止多元結構中極端狀況陷入無窮迴圈
    
    while B and max_steps > 0:
        max_steps -= 1
        _, R = _poly_divmod(A, B)
        # 如果餘式沒有進展（無法被 B 的首項整除且不為空），則視為互質
        if B == R or (R and min(R.keys(), key=_monomial_key) == min(A.keys(), key=_monomial_key) and len(R) >= len(A)):
            break
        A, B = B, R
        
    if A:
        leading_mono = min(A.keys(), key=_monomial_key)
        leading_coeff = A[leading_mono]
        if leading_coeff != 0:
            return {k: v / leading_coeff for k, v in A.items()}
    return {("num", Fraction(1)): Fraction(1)}


def _simplify_poly_fraction(num_expr: _Normal, den_expr: _Normal) -> tuple[_Normal, _Normal]:
    """利用單項式因式提取與多項式 GCD 對分式進行完整約分"""
    num_poly = _to_poly(num_expr)
    den_poly = _to_poly(den_expr)
    if not num_poly or not den_poly:
        return num_expr, den_expr

    # 1. 提取分子所有項的共同變數與次數 (Monomial Content)
    num_common_p = None
    for mono in num_poly.keys():
        p = _get_powers(mono)
        if num_common_p is None:
            num_common_p = p
        else:
            num_common_p = {v: min(num_common_p[v], p.get(v, Fraction(0))) for v in num_common_p.keys()}
    num_common_p = {v: e for v, e in num_common_p.items() if e > 0} if num_common_p else {}

    # 2. 提取分母所有項的共同變數與次數
    den_common_p = None
    for mono in den_poly.keys():
        p = _get_powers(mono)
        if den_common_p is None:
            den_common_p = p
        else:
            den_common_p = {v: min(den_common_p[v], p.get(v, Fraction(0))) for v in den_common_p.keys()}
    den_common_p = {v: e for v, e in den_common_p.items() if e > 0} if den_common_p else {}

    # 3. 找出分子與分母共同可約去的變數交集 (例如此處的 b)
    shared_p = {v: min(num_common_p.get(v, Fraction(0)), den_common_p.get(v, Fraction(0))) for v in num_common_p.keys() & den_common_p.keys()}
    shared_p = {v: e for v, e in shared_p.items() if e > 0}

    # 4. 計算數值係數的最大公因數 (GCD)
    from math import gcd
    def poly_coeff_gcd(p):
        coeffs = list(p.values())
        if not coeffs: return Fraction(1)
        lcm_den = 1
        for c in coeffs:
            lcm_den = lcm(lcm_den, c.denominator)
        g_num = 0
        for c in coeffs:
            g_num = gcd(g_num, abs(c.numerator * (lcm_den // c.denominator)))
        return Fraction(g_num, lcm_den)

    num_c = poly_coeff_gcd(num_poly)
    den_c = poly_coeff_gcd(den_poly)
    shared_c = Fraction(gcd(num_c.numerator, den_c.numerator), lcm(num_c.denominator, den_c.denominator))

    # 5. 如果有共同的單項式因式或數值公因數，執行約分
    if shared_p or shared_c != 1:
        def reduce_poly(poly, s_p, s_c):
            new_poly = {}
            for mono, coeff in poly.items():
                m_p = _get_powers(mono)
                rem_p = {}
                for v, e in m_p.items():
                    diff = e - s_p.get(v, Fraction(0))
                    if diff > 0:
                        rem_p[v] = diff
                rem_factors = []
                for v, e in sorted(rem_p.items(), key=repr):
                    if e == 1:
                        rem_factors.append(v)
                    elif e > 1:
                        rem_factors.append(("pow", v, e))
                rem_mono = _plain_product(rem_factors)
                new_poly[rem_mono] = new_poly.get(rem_mono, Fraction(0)) + (coeff / s_c)
            return new_poly

        num_poly = reduce_poly(num_poly, shared_p, shared_c)
        den_poly = reduce_poly(den_poly, shared_p, shared_c)

    # 6. 接下來才進行傳統的多項式輾轉相除法（處理如 x+1 等多項式公因式）
    gcd_poly = _poly_gcd(num_poly, den_poly)
    if not (len(gcd_poly) == 1 and ("num", Fraction(1)) in gcd_poly and gcd_poly[("num", Fraction(1))] == 1):
        num_q, num_r = _poly_divmod(num_poly, gcd_poly)
        den_q, den_r = _poly_divmod(den_poly, gcd_poly)
        if not num_r and not den_r:
            num_poly = num_q
            den_poly = den_q

    def poly_to_normal(p: dict[_Normal, Fraction]) -> _Normal:
        terms = []
        for m, c in p.items():
            terms.append(_normalize_product([("num", c), m], []))
        return _combine_commutative("+", terms)

    return poly_to_normal(num_poly), poly_to_normal(den_poly)


class Result:
    """The result of an algebraic operation.

    ``Result`` objects are immutable expression trees.  Operations therefore
    create a new result and leave their operands untouched.
    """

    __slots__ = ("_node",)

    def __init__(self, value: _Operand | _Node) -> None:
        if isinstance(value, Result):
            self._node = value._node
        elif isinstance(value, Var):
            self._node = _Atom(value.code)
        elif isinstance(value, Real):
            self._node = _Atom(str(value), is_number=True)
        elif isinstance(value, (_Atom, _Binary, _SquareRoot, _Power)):
            self._node = _simplify_node(value)
        else:
            raise TypeError(f"unsupported algebraic value: {type(value).__name__}")

    @staticmethod
    def _coerce(value: _Operand) -> Result:
        return value if isinstance(value, Result) else Result(value)

    def _binary(self, operator: str, other: _Operand) -> Result:
        right = self._coerce(other)
        return Result(_Binary(operator, self._node, right._node))

    def _reflected_binary(self, operator: str, other: _Operand) -> Result:
        left = self._coerce(other)
        return Result(_Binary(operator, left._node, self._node))

    def __add__(self, other: _Operand) -> Result:
        return self._binary("+", other)

    def __radd__(self, other: _Operand) -> Result:
        return self._reflected_binary("+", other)

    def __sub__(self, other: _Operand) -> Result:
        return self._binary("-", other)

    def __rsub__(self, other: _Operand) -> Result:
        return self._reflected_binary("-", other)

    def __mul__(self, other: _Operand) -> Result:
        return self._binary("*", other)

    def __rmul__(self, other: _Operand) -> Result:
        return self._reflected_binary("*", other)

    def __truediv__(self, other: _Operand) -> Result:
        return self._binary("/", other)

    def __rtruediv__(self, other: _Operand) -> Result:
        return self._reflected_binary("/", other)

    def __pow__(self, exponent: Real) -> Result:
        if not isinstance(exponent, Real):
            raise TypeError("an exponent must be a real number")
        return Result(_Power(self._node, exponent))

    def sqrt(self) -> Result:
        """Return the symbolic square root of this expression."""
        return Result(_SquareRoot(self._node))

    def substitute(
        self,
        values: Mapping[str | Var, Real | Var] | None = None,
        **kwargs: Real | Var,
    ) -> Real | Result:
        """Substitute values for variables and evaluate when possible.

        Values may be supplied by variable name, by ``Var`` object, or as
        keyword arguments: ``expression.substitute({x: 2})`` and
        ``expression.substitute(x=2)`` are both supported.  Substituting a
        ``Var`` returns a symbolic ``Result``; purely numeric substitutions
        retain the existing evaluation behaviour.
        """
        prepared = _prepare_values(values, kwargs)
        if any(isinstance(value, Var) for value in prepared.values()):
            return Result(_substitute_node(self._node, prepared))
        return _evaluate(self._node, prepared)

    evaluate = substitute

    def __str__(self) -> str:
        return _format(self._node)

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, (Result, Var, Real)):
            return NotImplemented
        other_result = other if isinstance(other, Result) else Result(other)
        difference = _Binary("-", self._node, other_result._node)
        return _normalize(difference) == ("num", Fraction(0))

    def __repr__(self) -> str:
        return f"Result({str(self)!r})"


class Var:
    """An algebraic variable identified by its printed name."""

    __slots__ = ("_code",)

    def __init__(self, code: str) -> None:
        if not isinstance(code, str):
            raise TypeError("a variable name must be a string")
        if not code:
            raise ValueError("a variable name cannot be empty")
        self._code = code

    @property
    def code(self) -> str:
        return self._code

    def as_result(self) -> Result:
        return Result(self)

    def __add__(self, other: _Operand) -> Result:
        return self.as_result() + other

    def __radd__(self, other: _Operand) -> Result:
        return other + self.as_result()

    def __sub__(self, other: _Operand) -> Result:
        return self.as_result() - other

    def __rsub__(self, other: _Operand) -> Result:
        return other - self.as_result()

    def __mul__(self, other: _Operand) -> Result:
        return self.as_result() * other

    def __rmul__(self, other: _Operand) -> Result:
        return other * self.as_result()

    def __truediv__(self, other: _Operand) -> Result:
        return self.as_result() / other

    def __rtruediv__(self, other: _Operand) -> Result:
        return other / self.as_result()

    def __pow__(self, exponent: Real) -> Result:
        return self.as_result() ** exponent

    def sqrt(self) -> Result:
        return self.as_result().sqrt()

    def substitute(
        self,
        values: Real | Var | Mapping[str | Var, Real | Var] | None = None,
        **kwargs: Real | Var,
    ) -> Real | Var:
        """Substitute and return this variable's value.

        A lone real value or ``Var`` may be passed directly, as in
        ``x.substitute(3)`` or ``x.substitute(y)``.
        Mapping and keyword forms behave like ``Result.substitute``.
        """
        if isinstance(values, (Real, Var)):
            if kwargs:
                raise TypeError("keyword values cannot accompany a direct value")
            return values
        prepared = _prepare_values(values, kwargs)
        value = prepared.get(self.code)
        if isinstance(value, Var):
            return value
        return _evaluate(_Atom(self.code), prepared)

    evaluate = substitute

    def __str__(self) -> str:
        return self._code

    def __repr__(self) -> str:
        return f"Var({self._code!r})"


# A descriptive alias for callers that prefer the longer name.
Expression = Result


_PRECEDENCE = {"+": 1, "-": 1, "*": 2, "/": 2, "**": 3}

# Tuples are used only as an internal canonical representation for equality.
_Normal: TypeAlias = tuple


def _prepare_values(
    values: Mapping[str | Var, Real | Var] | None,
    kwargs: Mapping[str, Real | Var],
) -> dict[str, Real | Var]:
    result: dict[str, Real | Var] = {}
    if values is not None:
        if not isinstance(values, Mapping):
            raise TypeError("substitution values must be a mapping")
        for variable, value in values.items():
            if isinstance(variable, Var):
                name = variable.code
            elif isinstance(variable, str):
                name = variable
            else:
                raise TypeError("substitution keys must be variable names or Var objects")
            if not isinstance(value, (Real, Var)):
                raise TypeError(f"the value of {name!r} must be a real number or Var")
            result[name] = value
    for name, value in kwargs.items():
        if not isinstance(value, (Real, Var)):
            raise TypeError(f"the value of {name!r} must be a real number or Var")
        result[name] = value
    return result


def _substitute_node(node: _Node, values: Mapping[str, Real | Var]) -> _Node:
    """Return an expression tree with the requested atoms replaced."""
    if isinstance(node, _Atom):
        if node.is_number or node.value not in values:
            return node
        value = values[node.value]
        if isinstance(value, Var):
            return _Atom(value.code)
        return Result(value)._node
    if isinstance(node, _SquareRoot):
        return _SquareRoot(_substitute_node(node.value, values))
    if isinstance(node, _Power):
        return _Power(_substitute_node(node.base, values), node.exponent)
    return _Binary(
        node.operator,
        _substitute_node(node.left, values),
        _substitute_node(node.right, values),
    )


def _evaluate(node: _Node, values: Mapping[str, Real]) -> Real:
    if isinstance(node, _Atom):
        if node.is_number:
            number = _number(node.value)
            if number is None:
                raise ValueError(f"cannot evaluate numeric value {node.value!r}")
            return number
        if node.value not in values:
            raise KeyError(f"no value supplied for variable {node.value!r}")
        return values[node.value]

    if isinstance(node, _SquareRoot):
        return sqrt(_evaluate(node.value, values))
    if isinstance(node, _Power):
        return _evaluate(node.base, values) ** node.exponent

    left = _evaluate(node.left, values)
    right = _evaluate(node.right, values)
    if node.operator == "+":
        return left + right
    if node.operator == "-":
        return left - right
    if node.operator == "*":
        return left * right
    return left / right


def _number(value: str) -> Fraction | None:
    try:
        return Fraction(value)
    except (ValueError, ZeroDivisionError):
        return None


def _combine_commutative(operator: str, values: list[_Normal]) -> _Normal:
    tag = "add" if operator == "+" else "mul"
    flattened: list[_Normal] = []
    for value in values:
        if value[0] == tag:
            flattened.extend(value[1:])
        else:
            flattened.append(value)

    # Addition of rational expressions is represented as one fraction.  This
    # deliberately happens before constant/term collection.
    if operator == "+" and any(value[0] == "div" for value in flattened):
        numerators: list[_Normal] = []
        denominators: list[_Normal] = []
        for value in flattened:
            if value[0] == "div":
                numerators.append(value[1])
                denominators.append(value[2])
            else:
                numerators.append(value)
                denominators.append(("num", Fraction(1)))
        common_denominator = _common_denominator(denominators)
        numerator_terms = []
        for numerator, denominator in zip(numerators, denominators):
            multiplier = _normalize_product(
                [common_denominator], [denominator]
            )
            numerator_terms.append(
                _normalize_product([numerator, multiplier], [])
            )
        combined_numerator = _combine_commutative("+", numerator_terms)
        return _normalize_product([combined_numerator], [common_denominator])

    # Expand multiplication over addition so equivalent elementary polynomial
    # forms compare equally, e.g. (x + y) * z == x * z + y * z.
    if operator == "*":
        for index, value in enumerate(flattened):
            if value[0] == "add":
                remaining = flattened[:index] + flattened[index + 1 :]
                products = [
                    _combine_commutative("*", [term, *remaining])
                    for term in value[1:]
                ]
                return _combine_commutative("+", products)
        return _normalize_product(flattened, [])

    # Collect equal monomials after expansion.  Numeric factors are treated as
    # coefficients, so a*b + a*b and 2*a*b share the same normal form.
    constant = Fraction(0)
    coefficients: dict[_Normal, Fraction] = {}
    for value in flattened:
        if value[0] == "num":
            constant += value[1]
            continue
        coefficient = Fraction(1)
        if value[0] == "mul":
            factors: list[_Normal] = []
            for factor in value[1:]:
                if factor[0] == "num":
                    coefficient *= factor[1]
                else:
                    factors.append(factor)
            monomial = _plain_product(factors)
        else:
            monomial = value
        coefficients[monomial] = coefficients.get(monomial, Fraction(0)) + coefficient

    terms: list[_Normal] = []
    for monomial, coefficient in coefficients.items():
        if coefficient:
            terms.append(
                _normalize_product([("num", coefficient), monomial], [])
            )
    if constant or not terms:
        terms.append(("num", constant))
    terms.sort(key=repr)
    if len(terms) == 1:
        return terms[0]
    return (tag, *terms)


def _plain_product(factors: list[_Normal]) -> _Normal:
    """Build a sorted product without recursively invoking normalization."""
    if not factors:
        return ("num", Fraction(1))
    factors.sort(key=repr)
    if len(factors) == 1:
        return factors[0]
    return ("mul", *factors)


def _expanded_product(factors: list[_Normal]) -> _Normal:
    """Build a product, distributing it when one of its factors is a sum."""
    if any(factor[0] == "add" for factor in factors):
        return _combine_commutative("*", factors)
    return _plain_product(factors)


def _common_denominator(denominators: list[_Normal]) -> _Normal:
    """Return a symbolic LCM for products of numeric and symbolic factors."""
    numeric_lcm = 1
    maximum_counts: dict[_Normal, int] = {}
    for denominator in denominators:
        factors = denominator[1:] if denominator[0] == "mul" else (denominator,)
        local_counts: dict[_Normal, int] = {}
        local_number = 1
        for factor in factors:
            if factor[0] == "num" and factor[1].denominator == 1:
                local_number *= abs(factor[1].numerator)
            else:
                local_counts[factor] = local_counts.get(factor, 0) + 1
        numeric_lcm = lcm(numeric_lcm, local_number)
        for factor, count in local_counts.items():
            maximum_counts[factor] = max(maximum_counts.get(factor, 0), count)

    factors = [
        factor
        for factor, count in maximum_counts.items()
        for _ in range(count)
    ]
    if numeric_lcm != 1 or not factors:
        factors.append(("num", Fraction(numeric_lcm)))
    return _plain_product(factors)


def _normalize_product(
    numerators: list[_Normal], denominators: list[_Normal]
) -> _Normal:
    """Flatten multiplication/division and cancel matching factors."""
    coefficient = Fraction(1)
    numerator_factors: list[_Normal] = []
    denominator_factors: list[_Normal] = []
    division_by_zero = False

    def collect(value: _Normal, inverted: bool = False) -> None:
        nonlocal coefficient, division_by_zero
        tag = value[0]
        if tag == "num":
            if inverted:
                if value[1] == 0:
                    division_by_zero = True
                else:
                    coefficient /= value[1]
            else:
                coefficient *= value[1]
            return
        if tag == "mul":
            for factor in value[1:]:
                collect(factor, inverted)
            return
        if tag == "pow" and value[2].denominator == 1:
            power = value[2].numerator
            for _ in range(abs(power)):
                collect(value[1], inverted if power > 0 else not inverted)
            return
        if tag == "div":
            collect(value[1], inverted)
            collect(value[2], not inverted)
            return
        (denominator_factors if inverted else numerator_factors).append(value)

    for value in numerators:
        collect(value)
    for value in denominators:
        collect(value, inverted=True)

    if division_by_zero:
        numerator = _plain_product(numerators)
        denominator = _plain_product(denominators)
        return ("div", numerator, denominator)
    if coefficient == 0:
        return ("num", Fraction(0))

    # Tuples are hashable, so factor multiplicities can be cancelled exactly.
    numerator_counts: dict[_Normal, int] = {}
    denominator_counts: dict[_Normal, int] = {}
    for factor in numerator_factors:
        numerator_counts[factor] = numerator_counts.get(factor, 0) + 1
    for factor in denominator_factors:
        denominator_counts[factor] = denominator_counts.get(factor, 0) + 1
    for factor in numerator_counts.keys() & denominator_counts.keys():
        cancelled = min(numerator_counts[factor], denominator_counts[factor])
        numerator_counts[factor] -= cancelled
        denominator_counts[factor] -= cancelled

    numerator_factors = [
        factor if count == 1 else ("pow", factor, Fraction(count))
        for factor, count in numerator_counts.items()
        if count
    ]
    denominator_factors = [
        factor if count == 1 else ("pow", factor, Fraction(count))
        for factor, count in denominator_counts.items()
        if count
    ]
    if coefficient.numerator != 1 or not numerator_factors:
        numerator_factors.append(("num", Fraction(coefficient.numerator)))
    if coefficient.denominator != 1:
        denominator_factors.append(("num", Fraction(coefficient.denominator)))

    # Cancellation is performed on factors first; the remaining polynomial
    # products are then expanded and like terms are collected.
    numerator = _expanded_product(numerator_factors)
    if not denominator_factors:
        return numerator
    return ("div", numerator, _expanded_product(denominator_factors))


def _normalize(node: _Node) -> _Normal:
    if isinstance(node, _Atom):
        number = _number(node.value) if node.is_number else None
        return ("num", number) if number is not None else ("var", node.value)

    if isinstance(node, _SquareRoot):
        value = _normalize(node.value)
        
        if node.known_imperfect:
            return ("sqrt", value)
            
        if value[0] == "num" and value[1] >= 0:
            numerator_root = isqrt(value[1].numerator)
            denominator_root = isqrt(value[1].denominator)
            if (
                numerator_root * numerator_root == value[1].numerator
                and denominator_root * denominator_root == value[1].denominator
            ):
                return ("num", Fraction(numerator_root, denominator_root))
        
        # --- 支援分式形式開根號 ---
        if value[0] == "div":
            num_expr, den_expr = value[1], value[2]
            
            # 1. 執行輾轉相除法消去公因式
            num_simp, den_simp = _simplify_poly_fraction(num_expr, den_expr)
            
            # 2. 上下同時嘗試開根號
            num_root = _poly_sqrt(num_simp)
            den_root = _poly_sqrt(den_simp)
            
            # 3. 如果上下都能完美開方，回傳開方後的分式結果
            if num_root is not None and den_root is not None:
                return _normalize_product([num_root], [den_root])
        else:
            # 原本的整式開根號邏輯
            poly_root = _poly_sqrt(value)
            if poly_root is not None:
                return poly_root
        # -------------------------------------
                
        return ("sqrt", value)

    if isinstance(node, _Power):
        return _normalize_power(_normalize(node.base), Fraction(str(node.exponent)))

    left = _normalize(node.left)
    right = _normalize(node.right)
    if node.operator in {"+", "*"}:
        return _combine_commutative(node.operator, [left, right])
    if node.operator == "-":
        if left == right:
            return ("num", Fraction(0))
        if left[0] == right[0] == "num":
            return ("num", left[1] - right[1])
        if right == ("num", Fraction(0)):
            return left
        negative_right = _normalize_product(
            [("num", Fraction(-1)), right], []
        )
        return _combine_commutative("+", [left, negative_right])

    if right == ("num", Fraction(0)):
        return ("div", left, right)  # Keep division by zero symbolic.
    return _normalize_product([left], [right])


def _normalize_power(base: _Normal, exponent: Fraction) -> _Normal:
    if exponent == 0:
        return ("num", Fraction(1))
    if exponent == 1:
        return base
    if base[0] == "num" and exponent.denominator == 1:
        try:
            return ("num", base[1] ** exponent.numerator)
        except ZeroDivisionError:
            return ("pow", base, exponent)
    if base[0] == "pow":
        return _normalize_power(base[1], base[2] * exponent)
    if base[0] == "add" and exponent.denominator == 1 and exponent > 0:
        # Repeated normalized multiplication performs distribution and then
        # combines equal monomials.
        return _combine_commutative("*", [base] * exponent.numerator)
    if base[0] == "mul" and exponent.denominator == 1:
        return _normalize_product(
            [_normalize_power(factor, exponent) for factor in base[1:]], []
        )
    if base[0] == "div" and exponent.denominator == 1:
        if exponent < 0:
            return _normalize_product(
                [_normalize_power(base[2], -exponent)],
                [_normalize_power(base[1], -exponent)],
            )
        return _normalize_product(
            [_normalize_power(base[1], exponent)],
            [_normalize_power(base[2], exponent)],
        )
    return ("pow", base, exponent)


def _normal_to_node(value: _Normal) -> _Node:
    tag = value[0]
    if tag == "num":
        return _Atom(str(value[1]), is_number=True)
    if tag == "var":
        return _Atom(value[1])
    if tag == "sqrt":
        # 封裝還原時，註記 known_imperfect=True
        return _SquareRoot(_normal_to_node(value[1]), known_imperfect=True)
    if tag == "pow":
        return _Power(_normal_to_node(value[1]), value[2])
    if tag in {"add", "mul"}:
        operator = "+" if tag == "add" else "*"
        nodes = [_normal_to_node(item) for item in value[1:]]
        result = nodes[0]
        for node in nodes[1:]:
            result = _Binary(operator, result, node)
        return result
    if tag == "sub":
        return _Binary("-", _normal_to_node(value[1]), _normal_to_node(value[2]))
    if tag == "div":
        return _Binary("/", _normal_to_node(value[1]), _normal_to_node(value[2]))
    raise ValueError(f"unknown normalized expression type: {tag}")


def _simplify_node(node: _Node) -> _Node:
    return _normal_to_node(_normalize(node))


def _format(node: _Node, parent_precedence: int = 0, right_side: bool = False) -> str:
    if isinstance(node, _Atom):
        return node.value
    if isinstance(node, _SquareRoot):
        return f"sqrt({_format(node.value)})"
    if isinstance(node, _Power):
        base = _format(node.base, _PRECEDENCE["**"])
        exponent = str(node.exponent)
        text = f"{base} ** {exponent}"
        if _PRECEDENCE["**"] < parent_precedence:
            return f"({text})"
        return text

    precedence = _PRECEDENCE[node.operator]
    left = _format(node.left, precedence)

    # The right operand of subtraction/division needs parentheses at equal
    # precedence, because these operators are not associative.
    needs_equal_precedence_parentheses = node.operator in {"-", "/"} or (
        node.operator == "*"
        and isinstance(node.right, _Binary)
        and node.right.operator == "/"
    )
    right_precedence = precedence + needs_equal_precedence_parentheses
    right = _format(node.right, right_precedence, right_side=True)
    text = f"{left} {node.operator} {right}"
    if precedence < parent_precedence:
        return f"({text})"
    return text
