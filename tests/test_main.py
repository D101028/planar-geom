import unittest
from fractions import Fraction

from algorithm import is_colinear, is_concurrent, is_concyclic, \
                      get_angle_bisector, get_perpendicular_foot, \
                      get_perpendicular, get_symmetrical_point
from objects import Var
from geom import Point, Line, Circle, Result, Vector

def exchange_var(r: Result, var1: Var, var2: Var):
    tmpv = Var('tmp')
    return r.substitute({var1.code: tmpv, var2.code: var1}).substitute({tmpv.code: var2})

class TestTriangle(unittest.TestCase):

    def setUp(self):
        self.a = 1
        self.b = Var("b")
        self.c = Var("c")

        self.A = Point(0, self.a)
        self.B = Point(self.b, 0)
        self.C = Point(self.c, 0)

    def test_centroid(self):
        """Test that the three medians of a triangle are concurrent at the centroid."""

        # Medians
        M_A = (self.B + self.C) / Fraction(2)
        M_B = (self.A + self.C) / Fraction(2)
        M_C = (self.B + self.A) / Fraction(2)

        lineA = Line.two_points(self.A, M_A)
        lineB = Line.two_points(self.B, M_B)
        lineC = Line.two_points(self.C, M_C)

        self.assertTrue(is_concurrent(lineA, lineB, lineC))

    def test_orthocenter(self):
        """Test that the three altitudes of a triangle are concurrent at the orthocenter."""
        # Altitudes
        # BC is on x-axis (y=0), so altitude from A is vertical (x=0)
        altA = get_perpendicular(self.A, self.B, self.C)

        # AC: slope is (a-0)/(0-c) = -a/c
        # Altitude from B (b, 0) has slope c/a
        altB = get_perpendicular(self.B, self.C, self.A)

        # AB: slope is (a-0)/(0-b) = -a/b
        # Altitude from C (c, 0) has slope b/a
        altC = get_perpendicular(self.C, self.A, self.B)

        self.assertTrue(is_concurrent(altA, altB, altC))

    def test_circumcenter(self):
        """Test that the three perpendicular bisectors of a triangle are concurrent at the circumcenter."""
        M_A = (self.B + self.C) / Fraction(2)
        M_B = (self.C + self.A) / Fraction(2)
        M_C = (self.A + self.B) / Fraction(2)

        lineA = get_perpendicular(M_A, self.B, self.C)
        lineB = get_perpendicular(M_B, self.C, self.A)
        lineC = get_perpendicular(M_C, self.A, self.B)

        self.assertTrue(is_concurrent(lineA, lineB, lineC))

    def test_incenter(self):
        """Test that the three angle bisectors of a triangle are concurrent at the incenter."""
        
        lineA = get_angle_bisector(self.B, self.A, self.C)
        lineB = get_angle_bisector(self.C, self.B, self.A)
        lineC = get_angle_bisector(self.A, self.C, self.B)

        self.assertTrue(is_concurrent(lineA, lineB, lineC))

    def test_part_of_nine_points_circle(self):
        """Test a part of nine points circle."""
        # Median
        M_A = (self.B + self.C) / Fraction(2)

        # Perp foot of A, B
        H_A = Point(0, 0)
        H_B = get_perpendicular_foot(self.B, self.A, self.C)
        
        # Middle of A, H
        # Find the orthocenter
        altA = Line(1, 0, 0)
        altB = Line.from_point_slope(self.B, self.c / self.a)
        H = altA.intersection(altB)[0]
        N_A = (self.A + H) / Fraction(2)

        self.assertTrue(is_concyclic(M_A, H_A, H_B, N_A))
        
    def test_nagel(self):
        ### Find the incenter ###        
        lB = get_angle_bisector(self.C, self.B, self.A)
        
        # exchange self.b and self.c in lineB
        a = exchange_var(lB.a, self.b, self.c)
        b = exchange_var(lB.b, self.b, self.c)
        c = exchange_var(lB.c, self.b, self.c)
        lC = Line(a, b, c)

        incenter = lC.intersection(lB)[0]

        ### Find the three perpendicular intersection ###
        X_A = get_perpendicular_foot(incenter, self.B, self.C)
        X_B = get_perpendicular_foot(incenter, self.C, self.A)
        # X_C = get_perpendicular_foot(incenter, self.A, self.B)

        lineA = Line.two_points(self.A, X_A)
        lineB = Line.two_points(self.B, X_B)

        # Exchange self.b and self.c in lineB
        t = Var('t') # tmp var
        a = lineB.a.substitute({'b': t, 'c': self.b}).substitute({'t': self.c})
        b = lineB.b.substitute({'b': t, 'c': self.b}).substitute({'t': self.c})
        c = lineB.c.substitute({'b': t, 'c': self.b}).substitute({'t': self.c})

        lineC = Line(a, b, c)

        self.assertTrue(is_concurrent(lineA, lineB, lineC))

    def test_problem_1(self):
        """
        Test to solve a planar geometry problem: \\
        *Given incenter I of the triangle ABC, 
        if D is the perpendicular foot of I to line BC, 
        and M is the middle of B, C, 
        then show that line IM bisects AD.*
        """
        # Find the incenter
        lineA = get_angle_bisector(self.B, self.A, self.C)
        lineB = get_angle_bisector(self.C, self.B, self.A)
        I = lineA.intersection(lineB)[0]

        D = Point(I.x, 0)
        M = (self.B + self.C) / Fraction(2)
        M_AD = (self.A + D) / Fraction(2)

        print(I)
        print(M)
        print(M_AD)

        self.assertTrue(is_colinear(I, M, M_AD))

    def test_problem_2(self):
        """
        Test to solve a planar geometry problem: \\
        *Given triangle ABC, if H is the orthocenter, and O is the circumcenter, 
        and let K be the middle of AH, and P is the point on line AC such that 
        line PK is perpendicular to line KB. 
        Prove that line OP is parallel to line BC.*
        """

        # Circumcenter
        M_A = (self.B + self.C) / Fraction(2)
        M_B = (self.C + self.A) / Fraction(2)
        lineA = get_perpendicular(M_A, self.B, self.C)
        lineB = get_perpendicular(M_B, self.C, self.A)
        O = lineA.intersection(lineB)[0]
        # Orthocenter
        altA = get_perpendicular(self.A, self.B, self.C)
        altB = get_perpendicular(self.B, self.C, self.A)
        H = altA.intersection(altB)[0]

        K = (self.A + H) / Fraction(2)

        # Find P' in line AC s.t. OP' // BC
        v_BC = Vector.from_points(self.B, self.C)
        P_prime = Line.from_two_points(self.A, self.C).intersection(Line.from_point_and_direct_vector(O, v_BC))[0]
        
        v_BK = Vector.from_points(self.B, K)
        v_KPprime = Vector.from_points(K, P_prime)
        
        self.assertTrue(v_BK.dot(v_KPprime) == 0)

    def test_problem_3(self):
        """
        Test to solve a planar geometry problem: \\
        *Given triangle ABC, let D be the foot of the perpendicular from A to BC.
        Let O be the circumcenter of triangle ABC and let A, E (A not equal to E) 
        be the intersections of line AD and the circumcircle of ABC. 
        Let X be the intersection of line AB and the line through E perpendicular to line OB. 
        Let Y be the intersection of line AC and the line through E perpendicular to line OC. 
        Prove that B, C, X, Y are concyclic.*
        """

        # D = get_perpendicular_foot(self.A, self.B, self.C)
        # lineAD = Line.from_two_points(self.A, D)

        # Circumcenter
        M_A = (self.B + self.C) / Fraction(2)
        M_B = (self.C + self.A) / Fraction(2)
        lineA = get_perpendicular(M_A, self.B, self.C)
        lineB = get_perpendicular(M_B, self.C, self.A)
        O = lineA.intersection(lineB)[0]
        
        # A1, A2 = lineAD.intersection(Circle.from_three_points(self.A, self.B, self.C))
        # E = A1 if A1 != self.A else A2

        # Use the property 1: E is the symmetric point of the orthocenter H w.r.t. BC
        altA = get_perpendicular(self.A, self.B, self.C)
        altB = get_perpendicular(self.B, self.C, self.A)
        H = altA.intersection(altB)[0] # orthocenter
        # E = get_symmetrical_point(H, Line.two_points(self.B, self.C))
        E = Point(0, H.y * (-1))

        X = get_perpendicular(E, O, self.B).intersection(Line.from_two_points(self.A, self.B))[0]
        Y = Point(exchange_var(X.x, self.b, self.c), exchange_var(X.y, self.b, self.c)) # Use symmetricity

        self.assertTrue(is_concyclic(self.B, self.C, X, Y))

    def test_property_1(self):
        """Test to prove the property 1 in `test_problem_3`."""
        D = get_perpendicular_foot(self.A, self.B, self.C)
        lineAD = Line.from_two_points(self.A, D)
        
        A1, A2 = lineAD.intersection(Circle.from_three_points(self.A, self.B, self.C))
        # E = A1 if A1 != self.A else A2

        print(A1)
        print(A2)

        # altA = get_perpendicular(self.A, self.B, self.C)
        # altB = get_perpendicular(self.B, self.C, self.A)
        # H = altA.intersection(altB)[0] # orthocenter
        # E1 = get_symmetrical_point(H, Line.two_points(self.B, self.C))

        # self.assertEqual(E, E1)
        # print(E)
        # print(E1)

class TestMain(unittest.TestCase):

    def test_var_substitute_with_var(self):
        x = Var("x")
        y = Var("y")

        self.assertIs(x.substitute(y), y)
        self.assertIs(x.substitute({x: y}), y)
        self.assertIs(x.substitute(x=y), y)

    def test_result_substitute_with_var(self):
        x = Var("x")
        y = Var("y")
        expression = x * 2 + 1

        substituted = expression.substitute({x: y})

        self.assertIsInstance(substituted, Result)
        self.assertEqual(substituted, y * 2 + 1)
        self.assertEqual(substituted.substitute({y: 3}), 7)

    def test_result_mixed_symbolic_substitution(self):
        x = Var("x")
        y = Var("y")
        z = Var("z")

        substituted = (x + y).substitute({x: z, y: 2})

        self.assertEqual(substituted, z + 2)

    def test(self):
        a = Var('a')
        b = Var('b')
        c = Var('c')
        d = Var('d')
        x = a + 2 * a.sqrt() + 1

        print(x.sqrt() - a.sqrt())


if __name__ == "__main__":
    unittest.main()


