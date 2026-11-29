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
    correspondientes a los ejes rotados y simplifica la ecuación.

    Recibe:
    - ecuacion: expresión o ecuación de SymPy.
    - x, y: variables originales.
    - u, v: variables de los ejes rotados.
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
        x: u * sp.cos(theta) - v * sp.sin(theta),
        y: u * sp.sin(theta) + v * sp.cos(theta)
    }

    ecuacion_rotada = sp.trigsimp(expresion.subs(sustitucion, simultaneous=True))

    return sp.collect(sp.expand(ecuacion_rotada), (u, v))
  

def diccionario_de_partida(ecuacion_rotada, u, v):
    """
    Obtiene la forma canónica de la parábola y la relación
    entre las variables canónicas y las variables rotadas.

    Recibe:
    - ecuacion_rotada: expresión de la parábola en u y v.
    - u, v: variables rotadas de SymPy.

    Devuelve un diccionario con:
    - ecuacion_canonica: ecuación en forma v**2 = 4*p*w.
    - relacion_variables: relación entre w y u.

    La función admite parábolas horizontales con término
    cuadrático en v, sin términos uv, u**2 ni v.
    """

    # Validar que la entrada sea una expresión de SymPy
    if not isinstance(ecuacion_rotada, sp.Expr):
        raise TypeError(
            "La ecuación rotada debe ser una expresión de SymPy."
        )

    # Validar que las variables sean símbolos distintos
    if not isinstance(u, sp.Symbol) or not isinstance(v, sp.Symbol):
        raise TypeError("u y v deben ser símbolos de SymPy.")

    if u == v:
        raise ValueError("Las variables u y v deben ser distintas.")

    # Validar que la expresión solo contenga u y v
    if ecuacion_rotada.free_symbols - {u, v}:
        raise ValueError("La expresión solo puede contener u y v.")

    # Convertir la expresión a polinomio
    try:
        polinomio = sp.Poly(ecuacion_rotada, u, v)
    except sp.PolynomialError as error:
        raise ValueError(
            "La ecuación debe ser un polinomio en u y v."
        ) from error

    # Validar que sea de segundo grado
    if polinomio.total_degree() != 2:
        raise ValueError("La ecuación debe ser de grado total 2.")

    # Extraer coeficientes
    a = polinomio.coeff_monomial(u**2)
    b = polinomio.coeff_monomial(u*v)
    c = polinomio.coeff_monomial(v**2)
    d = polinomio.coeff_monomial(u)
    e = polinomio.coeff_monomial(v)
    f = polinomio.coeff_monomial(1)

    # Validar la estructura de la parábola
    if (
        c == 0 or d == 0
        or a != 0 or b != 0 or e != 0
    ):
        raise ValueError(
            "La ecuación no corresponde a una parábola "
            "horizontal de la forma admitida."
        )

    # Despejar v**2
    coeficiente = sp.simplify(-d/c)
    vertice_u = sp.simplify(-f/d)

    # Definir la variable canónica w
    w = sp.Symbol('w', real=True)

    # Establecer la relación entre w y u
    relacion_variables = sp.Eq(w, u - vertice_u)

    # Obtener la ecuación canónica
    ecuacion_canonica = sp.Eq(
        v**2,
        coeficiente*w
    )

    return {
        "ecuacion_canonica": ecuacion_canonica,
        "relacion_variables": relacion_variables
    }
    
def trasladar_ecuacion(ecuacion_rotada, u, v, z, n, datos_partida):
    """
    Traslada el origen de los ejes rotados al vértice
    de la parábola y obtiene su ecuación canónica.

    Recibe:
    - ecuacion_rotada: expresión de la parábola en u y v.
    - u, v: variables de los ejes rotados.
    - z, n: variables de los ejes trasladados.
    - datos_partida: diccionario obtenido mediante
      diccionario_de_partida().

    Devuelve un diccionario con:
    - ecuacion_canonica2: ecuación simplificada.
    - relacion_variables2: sustituciones de la traslación.
    """

    # Validar la expresión
    if not isinstance(ecuacion_rotada, sp.Expr):
        raise TypeError(
            "La ecuación rotada debe ser una expresión de SymPy."
        )

    # Validar las variables
    variables = (u, v, z, n)

    if not all(isinstance(var, sp.Symbol) for var in variables):
        raise TypeError("Todas las variables deben ser símbolos de SymPy.")

    if len(set(variables)) != 4:
        raise ValueError("Las variables deben ser distintas.")

    # Validar el diccionario recibido
    if not isinstance(datos_partida, dict):
        raise TypeError("Los datos de partida deben ser un diccionario.")

    if "ecuacion_canonica" not in datos_partida or "relacion_variables" not in datos_partida:
        raise ValueError("El diccionario no contiene los datos necesarios.")

    relacion = datos_partida["relacion_variables"]

    if not isinstance(relacion, sp.Equality):
        raise TypeError("La relación entre variables debe ser una igualdad de SymPy.")

    # Identificar la variable canónica w
    w = relacion.lhs

    if not isinstance(w, sp.Symbol):
        raise ValueError("La variable canónica debe ser un símbolo.")

    # Despejar u en términos de w
    despeje_u = sp.solve(relacion, u)

    if len(despeje_u) != 1:
        raise ValueError("No se pudo obtener una traslación única.")

    # Expresar u en términos de z
    sustitucion_u = despeje_u[0].subs(w, z)

    # Realizar la traslación de los ejes
    relacion_traslacion = {
        u: sustitucion_u,
        v: n
    }

    ecuacion_trasladada = sp.expand(
        ecuacion_rotada.subs(
            relacion_traslacion,
            simultaneous=True
        )
    )

    # Simplificar y obtener la ecuación canónica
    polinomio = sp.Poly(ecuacion_trasladada, z, n)

    if (
        polinomio.total_degree() != 2
        or polinomio.coeff_monomial(n**2) == 0
        or polinomio.coeff_monomial(z) == 0
        or polinomio.coeff_monomial(z**2) != 0
        or polinomio.coeff_monomial(z*n) != 0
        or polinomio.coeff_monomial(n) != 0
        or polinomio.coeff_monomial(1) != 0
    ):
        raise ValueError(
            "La ecuación no pudo reducirse a la forma canónica esperada."
        )

    coeficiente = sp.simplify(
        -polinomio.coeff_monomial(z) /
        polinomio.coeff_monomial(n**2)
    )

    ecuacion_canonica2 = sp.Eq(n**2, coeficiente*z)

    return {
        "ecuacion_canonica2": ecuacion_canonica2,
        "relacion_variables2": relacion_traslacion
    }


def calcular_parametro(datos_partida, v):
    """
    Calcula el parámetro de una parábola a partir
    de su ecuación canónica.

    Recibe:
    - datos_partida: diccionario obtenido mediante
      diccionario_de_partida().
    - v: variable de la ecuación canónica.

    Devuelve:
    - parametro: valor del parámetro p.
    """

    # Validar el diccionario
    if not isinstance(datos_partida, dict):
        raise TypeError("Los datos de partida deben ser un diccionario.")

    if "ecuacion_canonica" not in datos_partida:
        raise ValueError("El diccionario no contiene la ecuación canónica.")

    if "relacion_variables" not in datos_partida:
        raise ValueError("El diccionario no contiene la relación entre variables.")

    # Validar la variable v
    if not isinstance(v, sp.Symbol):
        raise TypeError("La variable v debe ser un símbolo de SymPy.")

    # Obtener la ecuación y la relación de variables
    ecuacion = datos_partida["ecuacion_canonica"]
    relacion = datos_partida["relacion_variables"]

    if not isinstance(ecuacion, sp.Equality):
        raise TypeError("La ecuación canónica debe ser una igualdad de SymPy.")

    if not isinstance(relacion, sp.Equality):
        raise TypeError("La relación entre variables debe ser una igualdad de SymPy.")

    # Obtener w directamente del diccionario
    w = relacion.lhs

    if not isinstance(w, sp.Symbol):
        raise ValueError("La variable canónica w debe ser un símbolo.")

    # Obtener el coeficiente de w
    coeficiente = ecuacion.rhs.coeff(w)

    # Validar la forma canónica
    if sp.simplify(ecuacion.lhs - v**2) != 0:
        raise ValueError("El lado izquierdo debe ser v**2.")

    if sp.simplify(ecuacion.rhs - coeficiente*w) != 0:
        raise ValueError("El lado derecho debe ser un múltiplo de w.")

    # Calcular el parámetro
    parametro = sp.simplify(coeficiente / 4)

    if parametro == 0:
        raise ValueError("El parámetro no puede ser cero.")

    return parametro
  
def obtener_vertice(datos_partida, u, v):
    """
    Obtiene el vértice de una parábola en coordenadas rotadas.

    Recibe:
    - datos_partida: diccionario obtenido mediante
      diccionario_de_partida().
    - u, v: variables de las coordenadas rotadas.

    Devuelve:
    - vertice: pareja ordenada (u_v, v_v).
    """

    # Validar el diccionario
    if not isinstance(datos_partida, dict):
        raise TypeError("Los datos de partida deben ser un diccionario.")

    if "ecuacion_canonica" not in datos_partida:
        raise ValueError("El diccionario no contiene la ecuación canónica.")

    if "relacion_variables" not in datos_partida:
        raise ValueError("El diccionario no contiene la relación entre variables.")

    # Validar las variables
    if not isinstance(u, sp.Symbol) or not isinstance(v, sp.Symbol):
        raise TypeError("Las variables deben ser símbolos de SymPy.")

    if u == v:
        raise ValueError("Las variables deben ser distintas.")

    # Obtener los datos del diccionario
    ecuacion = datos_partida["ecuacion_canonica"]
    relacion = datos_partida["relacion_variables"]

    if not isinstance(ecuacion, sp.Equality):
        raise TypeError("La ecuación canónica debe ser una igualdad de SymPy.")

    if not isinstance(relacion, sp.Equality):
        raise TypeError("La relación entre variables debe ser una igualdad de SymPy.")

    # Validar la forma de la ecuación canónica
    if sp.simplify(ecuacion.lhs - v**2) != 0:
        raise ValueError("La ecuación debe tener la forma canónica v**2 = k*w.")

    # Obtener la coordenada u del vértice
    expresion_w = relacion.rhs

    if (
        sp.simplify(sp.diff(expresion_w, u) - 1) != 0
        or sp.simplify(sp.diff(expresion_w, v)) != 0
        or sp.simplify(sp.diff(expresion_w, u, 2)) != 0
    ):
        raise ValueError("La relación entre variables no tiene la forma esperada.")

    vertice_u = sp.simplify(u - expresion_w)

    # La coordenada v del vértice es cero
    vertice = (vertice_u, sp.Integer(0))

    return vertice
def obtener_foco(vertice, parametro):
    """
    Obtiene el foco de una parábola en coordenadas rotadas.

    Recibe:
    - vertice: pareja ordenada (u_v, v_v).
    - parametro: parámetro p de la parábola.

    Devuelve:
    - foco: pareja ordenada (u_f, v_f).
    """

    # Validar el vértice
    if not isinstance(vertice, (tuple, list)):
        raise TypeError("El vértice debe ser una pareja ordenada.")

    if len(vertice) != 2:
        raise ValueError("El vértice debe contener dos coordenadas.")

    # Validar el parámetro
    if not isinstance(parametro, (sp.Expr, int, float)):
        raise TypeError("El parámetro debe ser un valor numérico.")

    parametro = sp.sympify(parametro)

    if parametro.is_number is not True:
        raise ValueError("El parámetro debe ser numérico.")

    if parametro == 0:
        raise ValueError("El parámetro no puede ser cero.")

    # Calcular las coordenadas del foco
    u_v, v_v = vertice

    foco = (
        sp.simplify(u_v + parametro),
        sp.simplify(v_v)
    )

    return foco

def obtener_directriz(vertice, parametro, u):
    """
    Obtiene la directriz de una parábola en coordenadas rotadas.

    Recibe:
    - vertice: pareja ordenada (u_v, v_v).
    - parametro: parámetro p de la parábola.
    - u: variable de la coordenada horizontal rotada.

    Devuelve:
    - directriz: ecuación de la recta u = u_v - p.
    """

    # Validar el vértice
    if not isinstance(vertice, (tuple, list)):
        raise TypeError("El vértice debe ser una pareja ordenada.")

    if len(vertice) != 2:
        raise ValueError("El vértice debe contener dos coordenadas.")

    # Validar el parámetro
    if not isinstance(parametro, (sp.Expr, int, float)):
        raise TypeError("El parámetro debe ser un valor numérico.")

    parametro = sp.sympify(parametro)

    if parametro.is_number is not True:
        raise ValueError("El parámetro debe ser numérico.")

    if parametro == 0:
        raise ValueError("El parámetro no puede ser cero.")

    # Validar la variable
    if not isinstance(u, sp.Symbol):
        raise TypeError("La variable u debe ser un símbolo de SymPy.")

    # Obtener la coordenada u del vértice
    u_v, v_v = vertice

    # Calcular la directriz
    directriz = sp.Eq(u, sp.simplify(u_v - parametro))

    return directriz
  
def obtener_eje_simetria(vertice, v):
    """
    Obtiene el eje de simetría de una parábola
    en coordenadas rotadas.

    Recibe:
    - vertice: pareja ordenada (u_v, v_v).
    - v: variable de la coordenada vertical rotada.

    Devuelve:
    - eje: ecuación del eje de simetría.
    """

    # Validar el vértice
    if not isinstance(vertice, (tuple, list)):
        raise TypeError("El vértice debe ser una pareja ordenada.")

    if len(vertice) != 2:
        raise ValueError("El vértice debe contener dos coordenadas.")

    # Validar la variable
    if not isinstance(v, sp.Symbol):
        raise TypeError("La variable v debe ser un símbolo de SymPy.")

    # Obtener la coordenada v del vértice
    u_v, v_v = vertice

    # Obtener el eje de simetría
    eje = sp.Eq(v, v_v)

    return eje

def clasificar_conica(ecuacion, x, y):
    """
    Clasifica una cónica mediante su discriminante.

    Recibe:
    - ecuacion: ecuación general de la cónica.
    - x, y: variables de SymPy.

    Devuelve:
    - clasificacion: tipo de cónica según su discriminante.
    """

    # Obtener los coeficientes de la ecuación
    A, B, C, D, E, F = obtener_coeficientes(ecuacion, x, y)

    # Validar que existan términos cuadráticos
    if all(sp.simplify(coef) == 0 for coef in (A, B, C)):
        raise ValueError("La ecuación no contiene términos cuadráticos.")

    # Calcular el discriminante
    discriminante = sp.simplify(B**2 - 4*A*C)

    # Clasificar la cónica
    if discriminante.is_zero:
        clasificacion = "parábola"

    elif discriminante.is_negative:
        clasificacion = "elipse"

    elif discriminante.is_positive:
        clasificacion = "hipérbola"

    else:
        raise ValueError("No fue posible determinar el signo del discriminante.")

    return clasificacion
