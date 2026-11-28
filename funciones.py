import sympy as sp

def obtener_coeficientes(ecuacion, x, y):
    """
    Extrae los coeficientes de una expresión polinómica
    de segundo grado en las variables x e y.

    Devuelve una tupla (A, B, C, D, E, F), correspondiente a:

    A*x**2 + B*x*y + C*y**2 + D*x + E*y + F
    """
    # 1. Validar el tipo de entrada
    if isinstance(ecuacion, sp.Equality):
        expresion = ecuacion.lhs - ecuacion.rhs

    elif isinstance(ecuacion, sp.Expr):
        expresion = ecuacion

    else:
        raise TypeError(
            "La entrada debe ser una expresión o ecuación de SymPy."
        )

    # 2. Validar las variables
    if not isinstance(x, sp.Symbol) or not isinstance(y, sp.Symbol):
        raise TypeError("x e y deben ser símbolos de SymPy.")

    if x == y:
        raise ValueError("Las variables x e y deben ser distintas.")

    if expresion.free_symbols - {x, y}:
        raise ValueError("La expresión solo puede contener x e y.")

    # 3. Comprobar que sea un polinomio
    try:
        polinomio = sp.Poly(expresion, x, y, domain="EX")

    except sp.PolynomialError as error:
        raise ValueError(
            "La expresión debe ser un polinomio en x e y."
        ) from error

    # 4. Comprobar el grado
    if polinomio.total_degree() != 2:
        raise ValueError(
            "La expresión debe tener grado total exactamente 2."
        )

    # 5. Extraer los coeficientes en orden
    A = polinomio.coeff_monomial(x**2)
    B = polinomio.coeff_monomial(x*y)
    C = polinomio.coeff_monomial(y**2)
    D = polinomio.coeff_monomial(x)
    E = polinomio.coeff_monomial(y)
    F = polinomio.coeff_monomial(1)

    return A, B, C, D, E, F
  
  
def calcular_angulo(A, B, C):
    """
    Calcula el ángulo de rotación para eliminar el término xy.

    En este caso se considera que A = C, por lo que:
    B*cos(2*theta) = 0.
    """

    if A != C:
        raise ValueError(
            "Esta función está diseñada para el caso A = C."
        )

    if B == 0:
        raise ValueError(
            "El término cruzado ya es inexistente."
        )

    ecuacion_angular = sp.Eq(B * sp.cos(2*sp.Symbol('theta')), 0)

    soluciones = sp.solve(ecuacion_angular, sp.Symbol('theta'))

    return soluciones[0]

def rotar_ecuacion(ecuacion, x, y, u, v, theta):
    """
    Sustituye las variables originales por las coordenadas
    rotadas y simplifica la ecuación.

    Recibe:
    - ecuacion: expresión o ecuación de SymPy.
    - x, y: variables originales.
    - u, v: variables rotadas.
    - theta: ángulo de rotación en radianes.

    Devuelve la expresión desarrollada en u y v.
    """

    if isinstance(ecuacion, sp.Equality):
        expresion = ecuacion.lhs - ecuacion.rhs
    elif isinstance(ecuacion, sp.Expr):
        expresion = ecuacion
    else:
        raise TypeError(
            "La entrada debe ser una expresión o ecuación de SymPy."
        )

    if not all(isinstance(var, sp.Symbol) for var in (x, y, u, v)):
        raise TypeError("Las variables deben ser símbolos de SymPy.")

    if len({x, y, u, v}) != 4:
        raise ValueError("Las variables deben ser distintas.")

    sustitucion = {
        x: u * sp.cos(theta) + v * sp.sin(theta),
        y: -u * sp.sin(theta) + v * sp.cos(theta)
    }

    ecuacion_rotada = expresion.subs(sustitucion, simultaneous=True)

    return sp.collect(sp.expand(ecuacion_rotada), (u, v))

