"""Planar geometry objects built on top of :mod:`objects` expressions."""

from __future__ import annotations

from dataclasses import dataclass
from math import isclose, sqrt
from numbers import Real
from typing import TypeAlias

from objects import Result, Var


Scalar: TypeAlias = Real | Var | Result


def _sqrt(value: Scalar) -> Scalar:
    if isinstance(value, Real):
        if value < 0 and not isclose(float(value), 0.0, abs_tol=1e-12):
            raise ValueError("cannot take the square root of a negative number")
        return sqrt(max(0.0, float(value)))
    return Result(value).sqrt()


def _zero(value: Scalar) -> bool:
    if isinstance(value, Real):
        return isclose(float(value), 0.0, abs_tol=1e-12)
    return value == 0


def _negative(value: Scalar) -> bool:
    return isinstance(value, Real) and value < 0 and not _zero(value)


@dataclass(frozen=True)
class Point:
    """A point with Cartesian coordinates."""

    x: Scalar
    y: Scalar

    def __add__(self, other: Vector | Point) -> Point:
        if not isinstance(other, (Vector, Point)):
            return NotImplemented
        return Point(self.x + other.x, self.y + other.y)

    def __sub__(self, other: Point | Vector) -> Vector | Point:
        if isinstance(other, Point):
            return Vector(self.x - other.x, self.y - other.y)
        if isinstance(other, Vector):
            return Point(self.x - other.x, self.y - other.y)
        return NotImplemented
    
    def __mul__(self, other: Scalar):
        if not isinstance(other, Scalar):
            return NotImplemented
        return Point(self.x * other, self.y * other)
    
    def __lmul__(self, other: Scalar):
        if not isinstance(other, Scalar):
            return NotImplemented
        return Point(other * self.x, other * self.y)
    
    def __truediv__(self, other: Scalar):
        if not isinstance(other, Scalar):
            return NotImplemented
        return Point(self.x / other, self.y / other)

    def __str__(self) -> str:
        return f"({self.x}, {self.y})"


@dataclass(frozen=True)
class Vector:
    """A free two-dimensional vector."""

    x: Scalar
    y: Scalar

    @classmethod
    def from_points(cls, start: Point, end: Point) -> Vector:
        return cls(end.x - start.x, end.y - start.y)

    def __add__(self, other: Vector) -> Vector:
        if not isinstance(other, Vector):
            return NotImplemented
        return Vector(self.x + other.x, self.y + other.y)

    def __sub__(self, other: Vector) -> Vector:
        if not isinstance(other, Vector):
            return NotImplemented
        return Vector(self.x - other.x, self.y - other.y)

    def __neg__(self) -> Vector:
        return Vector(-1 * self.x, -1 * self.y)

    def __mul__(self, scalar: Scalar) -> Vector:
        if not isinstance(scalar, (Real, Var, Result)):
            return NotImplemented
        return Vector(self.x * scalar, self.y * scalar)

    def __rmul__(self, scalar: Scalar) -> Vector:
        return self * scalar

    def __truediv__(self, scalar: Scalar) -> Vector:
        return Vector(self.x / scalar, self.y / scalar)

    def dot(self, other: Vector) -> Scalar:
        if not isinstance(other, Vector):
            raise TypeError("the dot product requires another Vector")
        return self.x * other.x + self.y * other.y

    def __matmul__(self, other: Vector) -> Scalar:
        return self.dot(other)

    @property
    def squared_length(self) -> Scalar:
        return self.dot(self)

    @property
    def length(self) -> Scalar:
        return _sqrt(self.squared_length)

    def __str__(self) -> str:
        return f"<{self.x}, {self.y}>"


@dataclass(frozen=True)
class Line:
    """A line represented by ``a*x + b*y + c = 0``."""

    a: Scalar
    b: Scalar
    c: Scalar

    def __post_init__(self) -> None:
        if _zero(self.a) and _zero(self.b):
            raise ValueError("a line requires at least one non-zero coefficient")

    @classmethod
    def from_point_slope(cls, point: Point, slope: Scalar | None) -> Line:
        """Construct from a point and slope; ``None`` denotes a vertical line."""
        if slope is None:
            return cls(1, 0, -1 * point.x)
        return cls(slope, -1, point.y - slope * point.x)

    point_slope = from_point_slope

    @classmethod
    def from_slope_intercept(cls, slope: Scalar, intercept: Scalar) -> Line:
        return cls(slope, -1, intercept)

    slope_intercept = from_slope_intercept
    
    @classmethod
    def from_point_and_direct_vector(cls, point: Point, direct_vector: Vector) -> Line:
        assert direct_vector.length != 0
        return cls(direct_vector.y, -1 * direct_vector.x, point.y * direct_vector.x - point.x * direct_vector.y)

    point_and_direct_vector = from_point_and_direct_vector
    
    @classmethod
    def from_two_points(cls, point1: Point, point2: Point) -> Line:
        direct_v = point2 - point1
        return cls.from_point_and_direct_vector(point1, direct_v)

    two_points = from_two_points

    @classmethod
    def through(cls, first: Point, second: Point) -> Line:
        if first == second:
            raise ValueError("two distinct points are required to define a line")
        return cls(
            first.y - second.y,
            second.x - first.x,
            first.x * second.y - second.x * first.y,
        )

    def contains(self, point: Point) -> bool:
        return _zero(self.a * point.x + self.b * point.y + self.c)

    def intersections(self, other: Line | Circle) -> tuple[Point, ...]:
        if isinstance(other, Circle):
            return other.intersections(self)
        if not isinstance(other, Line):
            raise TypeError("a line can intersect only another Line or Circle")
        determinant = self.a * other.b - other.a * self.b
        if _zero(determinant):
            if (
                _zero(self.a * other.c - other.a * self.c)
                and _zero(self.b * other.c - other.b * self.c)
            ):
                raise ValueError("coincident lines have infinitely many intersections")
            return ()
        x = (self.b * other.c - other.b * self.c) / determinant
        y = (self.c * other.a - other.c * self.a) / determinant
        return (Point(x, y),)

    intersection = intersections

    def __and__(self, other: Line | Circle) -> tuple[Point, ...]:
        return self.intersections(other)

    def __str__(self) -> str:
        return f"{self.a}*x + {self.b}*y + {self.c} = 0"


@dataclass(frozen=True)
class Circle:
    """A circle represented by its center and radius."""

    center: Point
    radius: Scalar

    def __post_init__(self) -> None:
        if _negative(self.radius):
            raise ValueError("a circle radius cannot be negative")

    @classmethod
    def from_center_radius(cls, center: Point, radius: Scalar) -> Circle:
        return cls(center, radius)

    center_radius = from_center_radius

    @classmethod
    def from_three_points(cls, first: Point, second: Point, third: Point) -> Circle:
        """Construct the unique circumcircle through three non-collinear points."""
        determinant = 2 * (
            first.x * (second.y - third.y)
            + second.x * (third.y - first.y)
            + third.x * (first.y - second.y)
        )
        if _zero(determinant):
            raise ValueError("three non-collinear points are required")
        first_squared = first.x**2 + first.y**2
        second_squared = second.x**2 + second.y**2
        third_squared = third.x**2 + third.y**2
        center_x = (
            first_squared * (second.y - third.y)
            + second_squared * (third.y - first.y)
            + third_squared * (first.y - second.y)
        ) / determinant
        center_y = (
            first_squared * (third.x - second.x)
            + second_squared * (first.x - third.x)
            + third_squared * (second.x - first.x)
        ) / determinant
        center = Point(center_x, center_y)
        radius = _sqrt((center_x - first.x) ** 2 + (center_y - first.y) ** 2)
        return cls(center, radius)

    three_points = from_three_points

    def contains(self, point: Point) -> bool:
        return _zero(
            (point.x - self.center.x) ** 2
            + (point.y - self.center.y) ** 2
            - self.radius**2
        )

    def intersections(self, other: Line | Circle) -> tuple[Point, ...]:
        if isinstance(other, Line):
            return self._intersections_with_line(other)
        if isinstance(other, Circle):
            return self._intersections_with_circle(other)
        raise TypeError("a circle can intersect only a Line or another Circle")

    intersection = intersections

    def _intersections_with_line(self, line: Line) -> tuple[Point, ...]:
        denominator = line.a**2 + line.b**2
        signed = line.a * self.center.x + line.b * self.center.y + line.c
        foot = Point(
            self.center.x - line.a * signed / denominator,
            self.center.y - line.b * signed / denominator,
        )
        remaining = self.radius**2 - signed**2 / denominator
        if _negative(remaining):
            return ()
        if _zero(remaining):
            return (foot,)
        scale = _sqrt(remaining / denominator)
        offset = Vector(-1 * line.b * scale, line.a * scale)
        return (foot + offset, foot - offset)

    def _intersections_with_circle(self, other: Circle) -> tuple[Point, ...]:
        difference = other.center - self.center
        distance_squared = difference.squared_length
        if _zero(distance_squared):
            if _zero(self.radius - other.radius):
                raise ValueError("coincident circles have infinitely many intersections")
            return ()
        distance = _sqrt(distance_squared)
        along = (self.radius**2 - other.radius**2 + distance_squared) / (2 * distance)
        height_squared = self.radius**2 - along**2
        if _negative(height_squared):
            return ()
        base = self.center + difference * (along / distance)
        if _zero(height_squared):
            return (base,)
        height = _sqrt(height_squared)
        perpendicular = Vector(-1 * difference.y, difference.x) * (height / distance)
        return (base + perpendicular, base - perpendicular)

    def __and__(self, other: Line | Circle) -> tuple[Point, ...]:
        return self.intersections(other)

    def __str__(self) -> str:
        return f"center={self.center}, radius={self.radius}"


CoordinatePoint = Point
