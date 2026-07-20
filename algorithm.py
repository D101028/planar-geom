from geom import Point, Line, Vector

def get_perpendicular(A: Point, B: Point, C: Point):
    """Return the line that goes through A and perpendicular to the line through B and C."""
    if C.y == B.y:
        return Line(1, 0, -1 * A.x)
    slope = -1 * (C.x - B.x) / (C.y - B.y)
    return Line.from_point_slope(A, slope)

def get_angle_bisector(A: Point, B: Point, C: Point):
    """Return the line of the angle bisector of the angle BAC."""
    v1 = B - A
    v2 = C - A
    u = v1 * v2.length
    v = v2 * v1.length
    b_v = u+v
    return Line.point_and_direct_vector(A, b_v)

def get_perpendicular_foot(A: Point, B: Point, C: Point):
    """Return the perpendicular foot of A to the line through B and C."""
    line = Line.two_points(B, C)
    return Point(
        A.x - line.a * (line.a * A.x + line.b * A.y + line.c) / (line.a ** 2 + line.b **2), 
        A.y - line.b * (line.a * A.x + line.b * A.y + line.c) / (line.a ** 2 + line.b **2)
    )

def get_symmetrical_point(A: Point, other: Point | Line):
    """Return the point symmetrical to `other` (a point of a line)."""
    if isinstance(other, Point):
        return other * 2 - A
    if isinstance(other, Line):
        line = other
        return Point(
        A.x - 2 * line.a * (line.a * A.x + line.b * A.y + line.c) / (line.a ** 2 + line.b **2), 
        A.y - 2 * line.b * (line.a * A.x + line.b * A.y + line.c) / (line.a ** 2 + line.b **2)
    )
    return NotImplemented

def is_colinear(A: Point, B: Point, C: Point):
    """Return True if the three points A, B, C are colinear."""
    det = A.x * B.y - A.y * B.x + B.x * C.y - B.y * C.x + C.x * A.y - C.y * A.x
    return det == 0

def is_concurrent(lineA: Line, lineB: Line, lineC: Line):
    """Return True if the three lines lineA, lineB, lineC are concurrent."""
    a1, b1, c1 = lineA.a, lineA.b, lineA.c
    a2, b2, c2 = lineB.a, lineB.b, lineB.c
    a3, b3, c3 = lineC.a, lineC.b, lineC.c

    det = a1 * b2 * c3 + b1 * c2 * a3 + c1 * a2 * b3 - a3 * b2 * c1 - a1 * b3 * c2 - a2 * b1 * c3
    return det == 0

def is_concyclic(A: Point, B: Point, C: Point, D: Point):
    """Return True if the four points A, B, C, D are concyclic."""
    x1, y1, x2, y2, x3, y3, x4, y4 = A.x, A.y, B.x, B.y, C.x, C.y, D.x, D.y
    a1, b1, c1, d1 = x1**2 + y1**2, x1, y1, 1
    a2, b2, c2, d2 = x2**2 + y2**2, x2, y2, 1
    a3, b3, c3, d3 = x3**2 + y3**2, x3, y3, 1
    a4, b4, c4, d4 = x4**2 + y4**2, x4, y4, 1

    return a1 * b2 * c3 * d4 - a1 * b2 * c4 * d3 - a1 * b3 * c2 * d4 + a1 * b3 * c4 * d2 + a1 * b4 * c2 * d3 - a1 * b4 * c3 * d2 \
         - a2 * b1 * c3 * d4 + a2 * b1 * c4 * d3 + a2 * b3 * c1 * d4 - a2 * b3 * c4 * d1 - a2 * b4 * c1 * d3 + a2 * b4 * c3 * d1 \
         + a3 * b1 * c2 * d4 - a3 * b1 * c4 * d2 - a3 * b2 * c1 * d4 + a3 * b2 * c4 * d1 + a3 * b4 * c1 * d2 - a3 * b4 * c2 * d1 \
         - a4 * b1 * c2 * d3 + a4 * b1 * c3 * d2 + a4 * b2 * c1 * d3 - a4 * b2 * c3 * d1 - a4 * b3 * c1 * d2 + a4 * b3 * c2 * d1 == 0
