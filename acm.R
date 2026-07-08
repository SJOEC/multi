##############################################################################
# ANÁLISIS DE CORRESPONDENCIAS MÚLTIPLE (ACM / MCA) — GUÍA COMPLETA PARA EL PARCIAL
# Basado en FactoMineR (tal como lo trabaja el profesor)
##############################################################################
#
# CÓMO USAR ESTE ARCHIVO EL DÍA DEL PARCIAL:
#   - Sección 1: TEORÍA completa del ACM, con todas las fórmulas, explicadas
#                de forma intuitiva. Léela primero si tienes tiempo de repasar.
#   - Sección 2: FUNCIONES COMPLETAS. mca_completo() corre MCA() y te imprime
#                TODO lo que normalmente pide el profesor (eig, coord, cos2,
#                contrib, individuos, suplementarias) de forma ordenada.
#   - Sección 3: FUNCIONES EXPRÉS. Son las que más usarás en el parcial,
#                porque el profesor casi siempre te da NÚMEROS SUELTOS
#                (una coordenada, un cos2, una contribución, un autovalor) y
#                te pide que completes el resto. No necesitas la base de
#                datos completa para usarlas.
#   - Sección 4: EJEMPLO COMPLETO reproducible de punta a punta con
#                FactoMineR::MCA(), interpretando cada salida.
#   - Sección 5: GRÁFICOS con factoextra (fviz_mca_*), con explicación de
#                cuándo usar cada uno.
#   - Sección 6: INTERPRETACIÓN PASO A PASO — cómo responder en el examen
#                cuando te muestran un mapa factorial o una tabla de salida.
#   - Sección 7: TABLA COMPARATIVA ACS vs ACM.
#   - Sección 8: CHULETA FINAL — una sola sección para repasar en 2 minutos.
#
##############################################################################



##############################################################################
# SECCIÓN 1 — TEORÍA COMPLETA DEL ACM
##############################################################################
#
# ---------------------------------------------------------------------------
# 1.1 ¿QUÉ ES EL ACM?
# ---------------------------------------------------------------------------
#
# El Análisis de Correspondencias Múltiple (ACM, en inglés MCA = Multiple
# Correspondence Analysis) es la EXTENSIÓN del Análisis de Correspondencias
# Simple (ACS) al caso de MÁS DE DOS variables categóricas (cualitativas).
#
# Mientras que el ACS analiza UNA tabla de contingencia (2 variables
# cualitativas cruzadas), el ACM analiza una tabla de INDIVIDUOS x VARIABLES,
# donde cada variable es categórica (con varias modalidades/categorías) y
# se cruza SIMULTÁNEAMENTE con todas las demás.
#
# Idea central: cada individuo (fila) tiene una serie de RESPUESTAS
# categóricas (por ejemplo: sexo, nivel educativo, estrato, satisfacción...).
# El ACM busca representar en un mapa (plano factorial) tanto a los
# INDIVIDUOS como a las MODALIDADES de las variables, de forma que:
#   - Individuos parecidos (que respondieron parecido) queden cerca.
#   - Modalidades que tienden a "ir juntas" (que son elegidas por los
#     mismos individuos) queden cerca entre sí.
#   - Modalidades poco compatibles (que casi nunca las elige el mismo
#     individuo) queden lejos entre sí.
#
# ---------------------------------------------------------------------------
# 1.2 ¿CUÁNDO SE USA?
# ---------------------------------------------------------------------------
#
# Se usa cuando se tiene una encuesta o base de datos con VARIAS variables
# CUALITATIVAS (nominales u ordinales tratadas como nominales) medidas sobre
# los mismos individuos, y se quiere:
#   - Resumir/visualizar la estructura de asociación entre TODAS las
#     variables a la vez (no solo un par).
#   - Encontrar perfiles de individuos (segmentación).
#   - Ver qué modalidades "definen" a ciertos grupos de individuos.
#
# Ejemplos típicos: encuestas de satisfacción con variables tipo
# Sí/No/Regular, encuestas sociodemográficas (sexo, estrato, nivel
# educativo, estado civil), cuestionarios de opinión con escalas Likert
# discretizadas, etc.
#
# ---------------------------------------------------------------------------
# 1.3 DIFERENCIAS ACS vs ACM (idea rápida, la tabla completa está en la
#     Sección 7)
# ---------------------------------------------------------------------------
#
#   ACS:  UNA tabla de contingencia (2 variables).      Función: CA()
#   ACM:  UNA tabla individuos x variables (>=2, en la  Función: MCA()
#         práctica casi siempre >2 variables).
#
# El ACM internamente transforma los datos en una MATRIZ DISYUNTIVA COMPLETA
# (o, equivalentemente, analiza la MATRIZ DE BURT), y luego aplica la MISMA
# lógica matemática del ACS (perfiles, distancia chi-cuadrado, SVD) sobre
# esa matriz transformada. Por eso el ACM también se conoce como "un ACS
# aplicado a la matriz disyuntiva completa".
#
# ---------------------------------------------------------------------------
# 1.4 MATRIZ DISYUNTIVA COMPLETA (Complete Disjunctive Table, CDT)
# ---------------------------------------------------------------------------
#
# Si tenemos n individuos y Q variables cualitativas activas, donde la
# variable q tiene K_q modalidades, la MATRIZ DISYUNTIVA COMPLETA "Z" (o
# también llamada "X" indicador) es una matriz de tamaño:
#
#     n  x  K       donde   K = suma_{q=1}^{Q} K_q   (nº total de modalidades)
#
# Cada individuo tiene, para cada variable, un 1 en la columna de la
# modalidad que eligió y un 0 en las demás columnas de esa variable.
# Es decir, cada individuo tiene exactamente Q unos en su fila (uno por
# cada variable), y el resto ceros.
#
# Ejemplo con 2 variables (Sexo: M/F, y Satisfacción: Alta/Media/Baja):
#
#   Individuo   Sexo_M  Sexo_F  Sat_Alta  Sat_Media  Sat_Baja
#      1          1       0        0         1          0
#      2          0       1        1         0          0
#      3          1       0        0         0          1
#
# Esta es la matriz sobre la que "conceptualmente" se aplica el ACS.
# FactoMineR NO nos obliga a construirla a mano: MCA() la arma internamente
# a partir de un data.frame de factores. Pero es importante saber que
# EXISTE, porque de ahí salen conceptos como "número de modalidades" (K),
# que aparece en varias fórmulas (regla de Benzécri, contribución promedio).
#
# ---------------------------------------------------------------------------
# 1.5 MATRIZ DE BURT
# ---------------------------------------------------------------------------
#
# La MATRIZ DE BURT es otra forma equivalente de resumir la información:
#
#     B = t(Z) %*% Z          (tamaño K x K)
#
# Es una "supertabla" de contingencia que contiene, en bloques, todas las
# tablas de contingencia cruzadas de cada par de variables (incluyendo la
# diagonal, que son tablas diagonales con los totales de cada modalidad).
#
# El ACM da EXACTAMENTE los mismos ejes/coordenadas si se calcula a partir
# de Z (matriz disyuntiva) o de B (matriz de Burt) — son dos caminos
# matemáticamente equivalentes. FactoMineR usa por defecto el enfoque vía Z,
# pero cuando el profesor habla de "la matriz de Burt" normalmente es para
# explicar de dónde sale la CORRECCIÓN DE BENZÉCRI (ver 1.11).
#
# ---------------------------------------------------------------------------
# 1.6 VARIABLES ACTIVAS vs SUPLEMENTARIAS
# ---------------------------------------------------------------------------
#
#   VARIABLES ACTIVAS: son las que ENTRAN en el cálculo de los ejes
#     factoriales (definen la estructura, la "geometría" del análisis).
#
#   VARIABLES SUPLEMENTARIAS (o ilustrativas): NO participan en el cálculo
#     de los ejes, pero SÍ se proyectan sobre los ejes ya calculados
#     (usando la fórmula de transición baricéntrica, igual que en ACS).
#     Sirven para "interpretar" o "cualificar" el mapa sin que distorsionen
#     la estructura principal. Pueden ser cualitativas (quali.sup) o
#     cuantitativas (quanti.sup).
#
#   INDIVIDUOS SUPLEMENTARIOS: individuos que no participan en el cálculo
#     de los ejes, pero se proyectan sobre ellos ya calculados (por ejemplo,
#     nuevos encuestados, o individuos "atípicos" que se quieren excluir del
#     cálculo pero sí ver dónde caen).
#
# En FactoMineR, esto se controla con los argumentos quali.sup, quanti.sup
# e ind.sup de la función MCA().
#
# ---------------------------------------------------------------------------
# 1.7 INDIVIDUOS Y MODALIDADES: LOS DOS "TIPOS DE PUNTOS" DEL MAPA
# ---------------------------------------------------------------------------
#
# El mapa factorial del ACM tiene DOS conjuntos de puntos superpuestos:
#
#   a) INDIVIDUOS (res$ind): cada persona/observación de la base de datos.
#      Su posición es un "promedio" (baricentro) de las modalidades que
#      eligió (respecto a las variables activas).
#
#   b) MODALIDADES (res$var, también llamadas "categorías"): cada
#      modalidad de cada variable activa (por ejemplo, "Sexo_M",
#      "Satisfacción_Alta", etc.). Su posición es el "centroide" (promedio)
#      de todos los individuos que eligieron esa modalidad.
#
# Por eso: si dos modalidades quedan CERCA, significa que tienden a ser
# elegidas por los MISMOS individuos (perfiles parecidos). Y un individuo
# queda cerca de las modalidades que él mismo eligió.
#
# ---------------------------------------------------------------------------
# 1.8 DISTANCIA CHI-CUADRADO EN ACM
# ---------------------------------------------------------------------------
#
# Igual que en ACS, la distancia entre dos modalidades j, j' (columnas de
# la matriz disyuntiva) se calcula ponderando por el inverso de la masa,
# y la distancia entre dos individuos i, i' se calcula ponderando por el
# inverso de las masas de las modalidades (que dependen del número de
# variables Q):
#
#     d²(i,i') = (1/Q) * suma_j (1/f_.j) * ( z_ij - z_i'j )²
#
# donde z_ij es 1 o 0 (si el individuo i tiene o no la modalidad j) y f_.j
# es la masa (frecuencia relativa) de la modalidad j. Esta distancia da más
# "peso" a coincidir/discrepar en modalidades RARAS (poco frecuentes) que
# en modalidades muy comunes — es la misma lógica chi-cuadrado del ACS.
#
# ---------------------------------------------------------------------------
# 1.9 INERCIA, AUTOVALORES Y VALORES SINGULARES
# ---------------------------------------------------------------------------
#
# Al aplicar la lógica del ACS sobre la matriz disyuntiva Z, se obtiene una
# descomposición en valores singulares (SVD), y de ahí:
#
#   - VALORES SINGULARES: la "raíz" de la importancia de cada eje.
#   - AUTOVALORES (lambda_alpha) = (valor singular_alpha)²  = INERCIA del
#     eje alpha. Miden cuánta "variabilidad" (información/asociación) capta
#     cada eje.
#   - INERCIA TOTAL: la suma de TODOS los autovalores. En ACM, la inercia
#     total tiene una fórmula conocida en función del número de variables
#     activas Q y del número total de modalidades K:
#
#         Inercia total = (K - Q) / Q
#
#     (K = número total de modalidades de las variables activas,
#      Q = número de variables activas)
#
#   - NÚMERO MÁXIMO DE EJES no triviales:
#
#         Nº máximo de ejes = K - Q
#
#     (K y Q definidos igual que arriba). Esto es MUY distinto al ACS
#     (donde el máximo era min(filas,columnas)-1): en ACM depende del total
#     de modalidades activas.
#
# ---------------------------------------------------------------------------
# 1.10 % DE INERCIA "BRUTO" EN ACM: EL PROBLEMA
# ---------------------------------------------------------------------------
#
# Una particularidad MUY importante del ACM (que el ACS no tiene): el
# primer autovalor de un ACM RARA VEZ supera 0.3-0.4, incluso cuando el
# análisis es "bueno". Esto es un ARTEFACTO MATEMÁTICO del ACM (viene de
# que la matriz disyuntiva tiene muchos ceros/unos y modalidades
# redundantes dentro de cada variable), NO significa que el análisis sea
# malo. Por eso el % de inercia "bruto" que da R (res.mca$eig[,2]) SUBESTIMA
# la verdadera calidad del análisis, y es aquí donde entra la CORRECCIÓN DE
# BENZÉCRI (siguiente punto).
#
# ---------------------------------------------------------------------------
# 1.11 CORRECCIÓN DE BENZÉCRI
# ---------------------------------------------------------------------------
#
# Benzécri propuso una fórmula para "corregir" los autovalores del ACM y
# obtener un % de inercia más realista, comparable a lo que veríamos en un
# ACS. La corrección SOLO se aplica a los autovalores mayores que 1/Q
# (los autovalores "significativos"; los demás se descartan / se ponen en
# 0, porque se consideran ruido).
#
# Fórmula de Benzécri para cada autovalor lambda_alpha > 1/Q:
#
#     lambda_alpha_corregido = ( Q/(Q-1) )² * ( lambda_alpha - 1/Q )²
#
# Luego el % de inercia corregido de cada eje es:
#
#     % corregido_alpha = lambda_alpha_corregido / suma(todos los lambda_corregidos) * 100
#
# INTERPRETACIÓN PRÁCTICA: en el parcial, cuando el profesor pregunta
# "¿qué % de la inercia explica el eje 1?", si el contexto es ACM lo más
# correcto (y lo que suele esperar) es dar el % corregido de Benzécri, NO
# el % bruto de res.mca$eig[,2], porque el bruto es engañosamente bajo.
# FactoMineR NO calcula esto automáticamente en el objeto MCA (hay que
# hacerlo aparte); en la Sección 3 tienes la función exprés benzecri().
#
# ---------------------------------------------------------------------------
# 1.12 REGLA DE LA INERCIA MEDIA (KAISER) PARA ACM
# ---------------------------------------------------------------------------
#
# Una regla práctica (análoga a "autovalor > 1" en Componentes Principales)
# para decidir cuántos ejes interpretar en ACM es la REGLA DE LA INERCIA
# MEDIA: se retienen los ejes cuyo autovalor SIN corregir supera el
# promedio de inercia por eje, que en ACM es:
#
#     inercia media = 1 / Q
#
# (Q = número de variables activas). Es decir: un eje "vale la pena" si
#
#     lambda_alpha > 1/Q
#
# Esta es también la MISMA condición que usa Benzécri para decidir qué
# autovalores corregir (ver 1.11) — no es casualidad, es la misma idea.
#
# ---------------------------------------------------------------------------
# 1.13 NÚMERO DE EJES A INTERPRETAR: CRITERIOS COMBINADOS
# ---------------------------------------------------------------------------
#
# En la práctica (y en el parcial) se combinan 3 criterios, en este orden
# de prioridad:
#
#   1) Regla de la inercia media: lambda_alpha > 1/Q  -> candidatos.
#   2) % de inercia ACUMULADO (con la corrección de Benzécri) hasta llegar
#      a un nivel razonable (ej. 60-80%).
#   3) INTERPRETABILIDAD: el eje debe tener SENTIDO al mirar qué
#      modalidades contribuyen más (contribuciones altas) — si un eje solo
#      lo definen 1-2 modalidades raras, puede no ser sustantivamente
#      interesante aunque supere el corte estadístico.
#
# En la mayoría de parciales, con los 2 primeros ejes (Dim 1 y Dim 2) basta
# para responder, porque son los que se grafican en fviz_mca_*().
#
# ---------------------------------------------------------------------------
# 1.14 COORDENADAS
# ---------------------------------------------------------------------------
#
# res.mca$var$coord   -> coordenadas de las MODALIDADES (variables activas)
#                        en cada eje. Es la posición en el mapa factorial.
# res.mca$ind$coord   -> coordenadas de los INDIVIDUOS en cada eje.
#
# El SIGNO de la coordenada no tiene significado absoluto (depende de una
# convención arbitraria del algoritmo): lo importante es la posición
# RELATIVA entre modalidades/individuos, no si es positiva o negativa en sí
# misma. Coordenadas con el MISMO signo en un eje están "del mismo lado";
# con signo opuesto, están en lados opuestos.
#
# ---------------------------------------------------------------------------
# 1.15 COS² (CALIDAD DE REPRESENTACIÓN)
# ---------------------------------------------------------------------------
#
# res.mca$var$cos2    -> cos2 de cada modalidad en cada eje.
# res.mca$ind$cos2    -> cos2 de cada individuo en cada eje.
#
# Fórmula (idéntica en espíritu a ACS): para el punto i (individuo o
# modalidad) en el eje alpha,
#
#     cos2_alpha(i) = coord_i,alpha² / suma_{TODOS los ejes} coord_i,alpha'²
#
# El denominador es la distancia² TOTAL del punto al origen (centro),
# sumando TODOS los ejes posibles (no solo los 2 que se grafican).
#
# INTERPRETACIÓN: cos2 mide qué tan bien representado (qué tan "fiel" es
# su posición) queda el punto EN ESE EJE/PLANO específico. Va de 0 a 1.
#   - cos2 alto (cerca de 1): el eje representa muy bien a ese punto; su
#     posición en el mapa (en ese eje) es confiable/interpretable.
#   - cos2 bajo (cerca de 0): el punto está mal representado en ese eje;
#     su verdadera posición está mejor explicada por OTROS ejes que no se
#     están mirando en el mapa 2D. No hay que sobre-interpretar su posición
#     en ese plano.
#   - Se puede sumar el cos2 de varios ejes (ej. eje1+eje2) para saber la
#     calidad de representación en el PLANO (no solo en un eje).
#
# REGLA DE COS2: no hay un umbral "oficial" único, pero en la práctica de
# parcial se suele usar: cos2 > 0.5 (o a veces 0.25 según el profesor) como
# "razonablemente bien representado". SIEMPRE aclara el umbral si el
# profesor no lo dio, o usa el criterio de "los cos2 más altos de la tabla".
#
# ---------------------------------------------------------------------------
# 1.16 CONTRIBUCIONES
# ---------------------------------------------------------------------------
#
# res.mca$var$contrib -> contribución (%) de cada modalidad a cada eje.
# res.mca$ind$contrib -> contribución (%) de cada individuo a cada eje.
#
# Fórmula: para el punto i en el eje alpha,
#
#     Contrib_alpha(i) = masa_i * coord_i,alpha² / lambda_alpha    (x100 = %)
#
# INTERPRETACIÓN: contribución mide cuánto "pesó"/influyó ese punto en la
# FORMACIÓN (construcción) del eje. Para cada eje, la suma de las
# contribuciones de TODAS las modalidades de las variables activas = 100%
# (y lo mismo para individuos).
#
# OJO: cos2 y contribución NO son lo mismo (igual que en ACS):
#   - cos2  = qué tan bien representado está el punto EN el eje.
#   - Contribución = cuánto influyó el punto en CREAR el eje (pesa masa,
#     es decir, frecuencia de la modalidad).
#   Una modalidad puede tener contribución alta pero cos2 bajo (si tiene
#   masa alta pero está mal representada), o viceversa (poca masa pero
#   perfectamente alineada con el eje).
#
# ---------------------------------------------------------------------------
# 1.17 REGLA DE LA CONTRIBUCIÓN PROMEDIO (contribución esperada bajo
#      "aporte igual para todos")
# ---------------------------------------------------------------------------
#
# Si TODAS las modalidades contribuyeran por igual a un eje, cada una
# aportaría:
#
#     Contribución promedio (%) = 100 / K
#
# donde K = número TOTAL de modalidades activas (sumando las de todas las
# variables activas, ver 1.4/1.9). Esta es la regla clave para decidir si
# una modalidad es "importante" para un eje:
#
#     Una modalidad es IMPORTANTE para el eje alpha si:
#         Contrib_alpha(modalidad) > 100/K
#
# (es decir, contribuye MÁS que el promedio esperado si todas aportaran
# lo mismo). Análogamente, para INDIVIDUOS la contribución promedio es
# 100/n (n = número de individuos activos).
#
# ---------------------------------------------------------------------------
# 1.18 CÓMO INTERPRETAR UN EJE (paso a paso)
# ---------------------------------------------------------------------------
#
#   1) Mira las contribuciones de TODAS las modalidades a ese eje
#      (res.mca$var$contrib[,eje]). Ordénalas de mayor a menor.
#   2) Selecciona las que superan 100/K (la contribución promedio).
#   3) Entre esas, mira su SIGNO de coordenada (positivo/negativo) y separa
#      en dos grupos: las del lado positivo y las del lado negativo.
#   4) Verifica el cos2 de esas modalidades (que sea razonablemente alto),
#      para asegurarte de que están bien representadas en ese eje y no es
#      un espejismo.
#   5) "Nombra" el eje con una etiqueta corta que resuma la oposición entre
#      ambos grupos. Ejemplo: si a un lado están "Satisfacción_Alta",
#      "Recomienda_Sí" y al otro "Satisfacción_Baja", "Recomienda_No", el
#      eje 1 se puede nombrar "Eje de satisfacción / recomendación".
#
# ---------------------------------------------------------------------------
# 1.19 CÓMO INTERPRETAR MODALIDADES CERCANAS
# ---------------------------------------------------------------------------
#
# Dos modalidades cercanas en el mapa (de la misma o de distintas
# variables) tienden a ser elegidas por LOS MISMOS individuos, es decir,
# están ASOCIADAS positivamente / son "compatibles" (co-ocurren con
# frecuencia). Ej: si "Estrato_Alto" y "Nivel_Universitario" quedan cerca,
# sugiere que las personas de estrato alto tienden a tener nivel
# universitario.
#
# ---------------------------------------------------------------------------
# 1.20 CÓMO INTERPRETAR MODALIDADES OPUESTAS (lados contrarios del eje)
# ---------------------------------------------------------------------------
#
# Modalidades en LADOS OPUESTOS de un mismo eje (una con coordenada muy
# positiva, otra muy negativa) representan perfiles CONTRASTANTES:
# rara vez son elegidas por el mismo individuo. Son las que definen los
# "polos" o "extremos" de ese eje.
#
# ---------------------------------------------------------------------------
# 1.21 CÓMO INTERPRETAR MODALIDADES ALEJADAS DEL ORIGEN (vs. cercanas al
#      origen)
# ---------------------------------------------------------------------------
#
#   - Una modalidad ALEJADA del origen (centro del mapa) es una modalidad
#     "distintiva" / poco común / que marca fuertemente un perfil
#     particular (suele tener BAJA frecuencia/masa, por eso "pesa" poco en
#     el promedio general y se aleja del centroide).
#   - Una modalidad CERCA del origen es una modalidad "promedio" / muy
#     frecuente / poco distintiva: no diferencia mucho a los individuos,
#     porque casi todos comparten (o casi nadie tiene un perfil raro
#     respecto a) esa modalidad. Su perfil se parece al perfil marginal
#     global.
#   OJO: estar lejos del origen NO garantiza estar bien representada
#   (revisa siempre el cos2); una modalidad puede verse "lejos" en el
#   gráfico 2D pero en realidad su verdadera distancia es aún mayor en
#   otro eje no graficado (cos2 bajo en ese plano).
#
# ---------------------------------------------------------------------------
# 1.22 CÓMO INTERPRETAR INDIVIDUOS
# ---------------------------------------------------------------------------
#
# La posición de un individuo es el promedio (baricentro) de las
# modalidades que eligió. Por eso:
#   - Un individuo cercano a ciertas modalidades comparte ese perfil.
#   - Individuos cercanos entre sí tienen respuestas parecidas en las
#     variables activas.
#   - Un individuo alejado del origen y con cos2 alto en un eje tiene un
#     perfil de respuesta "atípico"/distintivo, coherente con las
#     modalidades ubicadas en esa misma zona del mapa.
#   - res.mca$ind$contrib te dice qué individuos "jalaron" más la
#     formación de cada eje (útil para detectar individuos influyentes o
#     atípicos).
#
# ---------------------------------------------------------------------------
# 1.23 CÓMO INTERPRETAR VARIABLES SUPLEMENTARIAS (quali.sup / quanti.sup)
# ---------------------------------------------------------------------------
#
# res.mca$quali.sup$coord  -> coordenadas de las modalidades de variables
#                              cualitativas suplementarias, YA proyectadas
#                              sobre los ejes calculados con las activas.
# res.mca$quali.sup$cos2   -> su calidad de representación.
# res.mca$quali.sup$v.test -> valor de prueba (v-test): si |v.test| > 2,
#                              la posición de esa modalidad suplementaria en
#                              ese eje es SIGNIFICATIVAMENTE distinta del
#                              centro (no es azar, hay asociación real con
#                              ese eje). Si |v.test| < 2, la diferencia con
#                              el promedio no es significativa.
#
# Estas variables NO participan en el cálculo de los ejes (no "jalan" el
# mapa), solo se muestran sobre él para ayudar a INTERPRETAR/nombrar los
# ejes con información externa. No tienen contribución (contrib = 0 por
# definición, porque no participan en la formación del eje).
#
# ---------------------------------------------------------------------------
# 1.24 CÓMO INTERPRETAR INDIVIDUOS SUPLEMENTARIOS (ind.sup)
# ---------------------------------------------------------------------------
#
# Igual lógica: son individuos que no participaron en construir los ejes,
# pero se proyectan sobre ellos. Sirven, por ejemplo, para validar el mapa
# con datos "nuevos", o para ver dónde caería un individuo con un perfil
# hipotético sin que distorsione el análisis principal.
#
##############################################################################



##############################################################################
# SECCIÓN 2 — FUNCIONES COMPLETAS (usando FactoMineR)
##############################################################################
#
# Requiere: FactoMineR (obligatorio), factoextra (para los gráficos de la
# Sección 5). Instala una sola vez si hace falta:
#   install.packages("FactoMineR")
#   install.packages("factoextra")

# Cargamos las librerías (si ya están instaladas). No fallar si factoextra
# no está, porque solo se necesita para gráficos.
if (!requireNamespace("FactoMineR", quietly = TRUE)) {
  stop("Este script necesita el paquete FactoMineR. Instálalo con: install.packages('FactoMineR')")
}
library(FactoMineR)
tiene_factoextra <- requireNamespace("factoextra", quietly = TRUE)
if (tiene_factoextra) library(factoextra)


# ---------------------------------------------------------------------------
# mca_completo(): corre MCA() y extrae/imprime TODO lo relevante para el
#                 parcial, de forma ordenada y comentada.
# ---------------------------------------------------------------------------
#
# Argumentos:
#   datos       : data.frame con las variables cualitativas (como factores).
#   quali.sup   : índices (o nombres) de columnas cualitativas suplementarias.
#   quanti.sup  : índices (o nombres) de columnas cuantitativas suplementarias.
#   ind.sup     : índices de individuos (filas) suplementarios.
#   ncp         : número de dimensiones a conservar en el objeto (default 5).
#   graph       : si TRUE, deja que MCA() dibuje sus gráficos por defecto.
#   n_top       : cuántas modalidades/individuos "top" mostrar en los
#                 resúmenes de contribución (default 10).
#
# Devuelve (de forma invisible): el objeto res.mca completo de FactoMineR,
# por si se quiere seguir explorando manualmente.
#
mca_completo <- function(datos, quali.sup = NULL, quanti.sup = NULL,
                         ind.sup = NULL, ncp = 5, graph = FALSE,
                         n_top = 10) {
  
  # ---- 1) Ejecutar el ACM ---------------------------------------------------
  res.mca <- MCA(datos, quali.sup = quali.sup, quanti.sup = quanti.sup,
                 ind.sup = ind.sup, ncp = ncp, graph = graph)
  
  # ---- 2) Info general: nº de individuos, variables activas y modalidades --
  vars_activas <- setdiff(seq_len(ncol(datos)), c(quali.sup, quanti.sup))
  Q <- length(vars_activas)                     # nº de variables activas
  K <- nrow(res.mca$var$coord)                  # nº total de modalidades activas
  n_ind <- nrow(res.mca$ind$coord)               # nº de individuos activos
  
  cat("=====================================================================\n")
  cat(" RESUMEN GENERAL DEL ACM\n")
  cat("=====================================================================\n")
  cat("Nº de individuos activos (n)          :", n_ind, "\n")
  cat("Nº de variables activas (Q)           :", Q, "\n")
  cat("Nº total de modalidades activas (K)   :", K, "\n")
  cat("Inercia media (1/Q) -> corte de ejes  :", round(1/Q, 4), "\n")
  cat("Contribución promedio por modalidad   :", round(100/K, 2), "%  (100/K)\n")
  cat("Contribución promedio por individuo   :", round(100/n_ind, 2), "%  (100/n)\n")
  cat("Nº máximo de ejes no triviales (K - Q) :", K - Q, "\n\n")
  
  # ---- 3) Autovalores, % inercia bruto y corregido (Benzécri) --------------
  cat("---------------------------------------------------------------------\n")
  cat(" AUTOVALORES (res.mca$eig)\n")
  cat("---------------------------------------------------------------------\n")
  print(round(res.mca$eig, 4))
  
  bz <- benzecri(res.mca$eig[, 1], Q)
  cat("\n--- Corrección de Benzécri (solo ejes con lambda > 1/Q) ---\n")
  print(round(bz, 2))
  cat("(usa el % corregido, no el % bruto, para reportar cuánta inercia\n",
      " explica cada eje: en ACM el % bruto SIEMPRE se ve artificialmente bajo)\n\n")
  
  # ---- 4) Coordenadas, cos2 y contribuciones de MODALIDADES -----------------
  cat("---------------------------------------------------------------------\n")
  cat(" MODALIDADES (variables activas) — res.mca$var\n")
  cat("---------------------------------------------------------------------\n")
  cat("\n-- Coordenadas (res.mca$var$coord) --\n")
  print(round(res.mca$var$coord, 3))
  cat("\n-- Cos2 (res.mca$var$cos2) --\n")
  print(round(res.mca$var$cos2, 3))
  cat("\n-- Contribuciones %, (res.mca$var$contrib) --\n")
  print(round(res.mca$var$contrib, 2))
  cat("(la suma por columna/eje debe dar 100)\n")
  print(round(colSums(res.mca$var$contrib), 2))
  
  cat("\n-- TOP", n_top, "modalidades por contribución al Eje 1 --\n")
  top1 <- sort(res.mca$var$contrib[, 1], decreasing = TRUE)[1:min(n_top, K)]
  print(round(top1, 2))
  if (ncol(res.mca$var$contrib) >= 2) {
    cat("\n-- TOP", n_top, "modalidades por contribución al Eje 2 --\n")
    top2 <- sort(res.mca$var$contrib[, 2], decreasing = TRUE)[1:min(n_top, K)]
    print(round(top2, 2))
  }
  
  # ---- 5) Individuos ----------------------------------------------------------
  cat("\n---------------------------------------------------------------------\n")
  cat(" INDIVIDUOS — res.mca$ind\n")
  cat("---------------------------------------------------------------------\n")
  cat("\n-- Coordenadas (primeras filas) --\n")
  print(round(head(res.mca$ind$coord), 3))
  cat("\n-- Cos2 (primeras filas) --\n")
  print(round(head(res.mca$ind$cos2), 3))
  cat("\n-- Contribuciones % (primeras filas) --\n")
  print(round(head(res.mca$ind$contrib), 3))
  
  # ---- 6) Variables suplementarias (si existen) ------------------------------
  if (!is.null(res.mca$quali.sup)) {
    cat("\n---------------------------------------------------------------------\n")
    cat(" VARIABLES CUALITATIVAS SUPLEMENTARIAS — res.mca$quali.sup\n")
    cat("---------------------------------------------------------------------\n")
    cat("\n-- Coordenadas --\n")
    print(round(res.mca$quali.sup$coord, 3))
    cat("\n-- Cos2 --\n")
    print(round(res.mca$quali.sup$cos2, 3))
    cat("\n-- v.test (|v.test| > 2 -> posición significativa en ese eje) --\n")
    print(round(res.mca$quali.sup$v.test, 2))
  }
  
  if (!is.null(res.mca$quanti.sup)) {
    cat("\n---------------------------------------------------------------------\n")
    cat(" VARIABLES CUANTITATIVAS SUPLEMENTARIAS — res.mca$quanti.sup\n")
    cat("---------------------------------------------------------------------\n")
    print(round(res.mca$quanti.sup$coord, 3))
  }
  
  if (!is.null(res.mca$ind.sup)) {
    cat("\n---------------------------------------------------------------------\n")
    cat(" INDIVIDUOS SUPLEMENTARIOS — res.mca$ind.sup\n")
    cat("---------------------------------------------------------------------\n")
    print(round(res.mca$ind.sup$coord, 3))
  }
  
  cat("\n=====================================================================\n")
  cat(" FIN DEL RESUMEN. El objeto 'res.mca' completo queda disponible.\n")
  cat("=====================================================================\n\n")
  
  invisible(res.mca)
}


##############################################################################
# SECCIÓN 3 — FUNCIONES EXPRÉS PARA EL PARCIAL
# (uso con SOLO los números que da la pregunta, sin la base completa)
##############################################################################

# ---- (1.15) cos2 a partir de las coordenadas de un punto en TODOS los ejes -
# Ej: "la modalidad Satisfaccion_Alta tiene coordenada 0.62 en el eje 1 y
#      0.18 en el eje 2. Halle el cos2 en el eje 1"
cos2_expres <- function(coord_eje_deseado, coords_todos_los_ejes) {
  # coords_todos_los_ejes debe INCLUIR coord_eje_deseado dentro del vector
  coord_eje_deseado^2 / sum(coords_todos_los_ejes^2)
}

# ---- (1.16) contribución de una modalidad/individuo a un eje --------------
# Ej: "la modalidad X tiene masa (frecuencia relativa) 0.30, coordenada
#      0.55 en el eje 1, y lambda_1 = 0.28. Halle la contribución (%)"
contribucion_expres <- function(masa, coord_eje, lambda_eje, en_porcentaje = TRUE) {
  val <- masa * coord_eje^2 / lambda_eje
  if (en_porcentaje) val * 100 else val
}

# ---- (1.9) % de inercia BRUTO de un eje, dado el vector completo de lambdas
porcentaje_inercia <- function(lambda_eje, todos_los_lambda) {
  lambda_eje / sum(todos_los_lambda) * 100
}

# ---- (1.11) CORRECCIÓN DE BENZÉCRI -----------------------------------------
# lambdas : vector de TODOS los autovalores (res.mca$eig[,1])
# Q       : número de variables activas
# Devuelve un data.frame con: lambda, lambda_corregido, % corregido y
# % corregido acumulado, SOLO para los ejes con lambda > 1/Q (los demás se
# descartan, como manda la corrección).
benzecri <- function(lambdas, Q) {
  corte <- 1 / Q
  candidatos <- lambdas[lambdas > corte]
  if (length(candidatos) == 0) {
    warning("Ningún autovalor supera 1/Q; revisa los datos.")
    return(NULL)
  }
  lambda_corr <- ((Q / (Q - 1))^2) * (candidatos - corte)^2
  pct_corr <- lambda_corr / sum(lambda_corr) * 100
  data.frame(
    eje                = paste0("Dim.", seq_along(candidatos)),
    lambda             = round(candidatos, 4),
    lambda_corregido   = round(lambda_corr, 4),
    pct_corregido      = round(pct_corr, 2),
    pct_corregido_acum = round(cumsum(pct_corr), 2)
  )
}

# ---- (1.17) contribución promedio (100/K) y (100/n) ------------------------
promedio_contribucion <- function(K) 100 / K   # K = nº total de modalidades activas
promedio_contribucion_individuos <- function(n) 100 / n  # n = nº de individuos

# ---- (1.9) inercia media (1/Q) y nº máximo de ejes -------------------------
inercia_media <- function(Q) 1 / Q
num_max_ejes  <- function(K, Q) K - Q

# ---- (1.12) ¿el eje "vale la pena" según la regla de inercia media? --------
eje_relevante <- function(lambda_eje, Q) lambda_eje > (1 / Q)

# ---- (1.23) proyección de una modalidad suplementaria (fórmula baricéntrica,
#      igual estructura que en ACS) ------------------------------------------
proy_suplementaria_mca <- function(perfil_S, coords_estandar_modalidad, lambda_alpha) {
  # perfil_S: vector de frecuencias relativas de individuos que comparten
  #           esa categoría suplementaria, respecto a cada modalidad activa
  #           usada para proyectar (rara vez se pide "a mano" en ACM; se usa
  #           más que todo para entender de dónde sale quali.sup$coord)
  (1 / sqrt(lambda_alpha)) * sum(perfil_S * coords_estandar_modalidad)
}

# ---- funciones "interpretar_..." : dan un veredicto en texto, para que en
#      el parcial solo copies/parafrasees la conclusión --------------------

interpretar_eje <- function(lambda_eje, Q) {
  if (eje_relevante(lambda_eje, Q)) {
    cat("El eje SÍ supera la inercia media (1/Q =", round(1/Q, 4),
        "), por lo tanto se considera un eje RELEVANTE para interpretar.\n")
  } else {
    cat("El eje NO supera la inercia media (1/Q =", round(1/Q, 4),
        "), por lo tanto, según la regla de la inercia media, NO se\n",
        "recomienda interpretarlo (se considera poco informativo / ruido).\n")
  }
}

interpretar_cos2 <- function(cos2_valor, umbral = 0.5) {
  if (cos2_valor >= umbral) {
    cat("cos2 =", round(cos2_valor, 3), "-> El punto está BIEN representado en\n",
        "este eje/plano (cos2 >=", umbral, "). Su posición en el mapa es confiable.\n")
  } else {
    cat("cos2 =", round(cos2_valor, 3), "-> El punto está MAL representado en\n",
        "este eje/plano (cos2 <", umbral, "). No conviene sobre-interpretar su\n",
        "posición aquí; su verdadera ubicación depende más de otros ejes.\n")
  }
}

interpretar_contribucion <- function(contrib_valor, K_o_n, es_individuo = FALSE) {
  promedio <- 100 / K_o_n
  etiqueta <- if (es_individuo) "individuo" else "modalidad"
  if (contrib_valor > promedio) {
    cat("Contribución =", round(contrib_valor, 2), "% > promedio (", round(promedio, 2),
        "%) -> este", etiqueta, "SÍ es importante en la formación de este eje.\n")
  } else {
    cat("Contribución =", round(contrib_valor, 2), "% <= promedio (", round(promedio, 2),
        "%) -> este", etiqueta, "NO fue determinante para formar este eje.\n")
  }
}

interpretar_modalidad <- function(nombre, coord, cos2, contrib, K) {
  cat("=== Modalidad:", nombre, "===\n")
  cat("Coordenada:", round(coord, 3),
      " | lado del eje:", ifelse(coord >= 0, "POSITIVO", "NEGATIVO"), "\n")
  interpretar_cos2(cos2)
  interpretar_contribucion(contrib, K, es_individuo = FALSE)
  cat("\n")
}

interpretar_individuo <- function(id, coord, cos2, contrib, n) {
  cat("=== Individuo:", id, "===\n")
  cat("Coordenada:", round(coord, 3),
      " | lado del eje:", ifelse(coord >= 0, "POSITIVO", "NEGATIVO"), "\n")
  interpretar_cos2(cos2)
  interpretar_contribucion(contrib, n, es_individuo = TRUE)
  cat("\n")
}


##############################################################################
# SECCIÓN 4 — EJEMPLO COMPLETO Y REPRODUCIBLE
##############################################################################

cat("\n\n============ SECCIÓN 4: EJEMPLO COMPLETO ============\n")

# Construimos una base de datos de juguete (encuesta simulada) con 4
# variables cualitativas ACTIVAS y 1 variable cualitativa SUPLEMENTARIA,
# solo para que el script sea 100% reproducible sin depender de un archivo
# externo. En el parcial reemplaza esto por tu propia base (read.csv, etc.)

set.seed(123)
n_personas <- 60

Satisfaccion <- factor(sample(c("Alta", "Media", "Baja"), n_personas,
                              replace = TRUE, prob = c(0.4, 0.35, 0.25)))
Recomendaria <- factor(ifelse(Satisfaccion == "Alta",
                              sample(c("Si", "No"), n_personas, replace = TRUE, prob = c(0.85, 0.15)),
                              ifelse(Satisfaccion == "Media",
                                     sample(c("Si", "No"), n_personas, replace = TRUE, prob = c(0.5, 0.5)),
                                     sample(c("Si", "No"), n_personas, replace = TRUE, prob = c(0.15, 0.85)))))
Frecuencia   <- factor(sample(c("Semanal", "Mensual", "Ocasional"), n_personas, replace = TRUE))
Canal        <- factor(sample(c("Web", "App", "Tienda"), n_personas, replace = TRUE))
Genero       <- factor(sample(c("F", "M"), n_personas, replace = TRUE))   # se usará como suplementaria

encuesta <- data.frame(Satisfaccion, Recomendaria, Frecuencia, Canal, Genero)

cat("\nEstructura de la base (activas: Satisfaccion, Recomendaria, Frecuencia,\n",
    " Canal; suplementaria: Genero):\n")
str(encuesta)

# ---- Ejecutamos el ACM con Genero como variable cualitativa suplementaria --
# (columna 5 = Genero)
res.mca <- MCA(encuesta, quali.sup = 5, graph = FALSE)

cat("\n--- res.mca$eig (autovalores y % inercia bruto) ---\n")
print(round(res.mca$eig, 4))

Q <- 4                                   # variables activas: Satisfaccion, Recomendaria, Frecuencia, Canal
K <- nrow(res.mca$var$coord)             # nº total de modalidades activas
cat("\nQ (variables activas) =", Q, " | K (modalidades activas) =", K, "\n")
cat("Inercia media (1/Q)   =", round(1/Q, 4), "\n")
cat("Contribución promedio (100/K) =", round(100/K, 2), "%\n")

cat("\n--- Corrección de Benzécri ---\n")
print(benzecri(res.mca$eig[, 1], Q))

cat("\n--- Coordenadas de modalidades (res.mca$var$coord) ---\n")
print(round(res.mca$var$coord, 3))

cat("\n--- Cos2 de modalidades (res.mca$var$cos2) ---\n")
print(round(res.mca$var$cos2, 3))

cat("\n--- Contribuciones de modalidades %, (res.mca$var$contrib) ---\n")
print(round(res.mca$var$contrib, 2))

cat("\n--- Modalidades cualitativas suplementarias (Genero) ---\n")
print(round(res.mca$quali.sup$coord, 3))
print(round(res.mca$quali.sup$cos2, 3))
print(round(res.mca$quali.sup$v.test, 2))

cat("\n--- Individuos (primeras filas) ---\n")
print(round(head(res.mca$ind$coord), 3))
print(round(head(res.mca$ind$contrib), 3))

# ---- Ejemplo de uso de las funciones exprés con estos resultados ----------
cat("\n--- Ejemplo de interpretar_modalidad() sobre 'Satisfaccion_Alta' ---\n")
interpretar_modalidad(
  nombre  = "Satisfaccion_Alta",
  coord   = res.mca$var$coord["Satisfaccion_Alta", 1],
  cos2    = res.mca$var$cos2["Satisfaccion_Alta", 1],
  contrib = res.mca$var$contrib["Satisfaccion_Alta", 1],
  K = K
)

# ---- También puedes correr mca_completo() para el resumen automático ------
# (se deja comentado para no duplicar toda la salida en este script; en el
#  parcial simplemente corre esta línea con tu propia base)
# res.mca2 <- mca_completo(encuesta, quali.sup = 5)


##############################################################################
# SECCIÓN 5 — GRÁFICOS (con factoextra)
##############################################################################
#
# Todos estos gráficos requieren library(factoextra). Si no la tienes:
#   install.packages("factoextra")
#
# A continuación se explica QUÉ muestra cada función y CUÁNDO usarla. El
# código está comentado para que lo actives según lo que pida la pregunta.

if (tiene_factoextra) {
  
  cat("\n\n============ SECCIÓN 5: GRÁFICOS ============\n")
  
  # ---- fviz_mca_var(): mapa de MODALIDADES --------------------------------
  # Úsalo cuando pidan "el mapa de categorías/modalidades" o quieran ver
  # cómo se agrupan/oponen las modalidades entre sí.
  #   col.var = "cos2"    -> colorea según calidad de representación
  #   col.var = "contrib" -> colorea según contribución al plano
  g_var <- fviz_mca_var(res.mca, repel = TRUE, col.var = "cos2",
                        title = "ACM - Mapa de modalidades (color = cos2)")
  print(g_var)
  
  # ---- fviz_mca_ind(): mapa de INDIVIDUOS ---------------------------------
  # Úsalo cuando pidan ver la dispersión/agrupación de los individuos
  # (por ejemplo, para detectar segmentos o individuos atípicos).
  #   habillage = "Satisfaccion" -> colorea los individuos según una variable
  g_ind <- fviz_mca_ind(res.mca, geom = "point", habillage = "Satisfaccion",
                        addEllipses = TRUE, repel = TRUE,
                        title = "ACM - Mapa de individuos coloreado por Satisfaccion")
  print(g_ind)
  
  # ---- fviz_mca_biplot(): INDIVIDUOS + MODALIDADES juntos -----------------
  # Úsalo cuando quieran ver TODO en un solo mapa (el más común para
  # "interpretación general" en el parcial).
  g_biplot <- fviz_mca_biplot(res.mca, repel = TRUE,
                              title = "ACM - Biplot (individuos + modalidades)")
  print(g_biplot)
  
  # ---- fviz_contrib(): gráfico de barras de CONTRIBUCIONES -----------------
  # Úsalo cuando pidan "¿qué modalidades contribuyen más al eje X?".
  # Dibuja también la línea roja de la contribución promedio (100/K).
  g_contrib1 <- fviz_contrib(res.mca, choice = "var", axes = 1, top = 10,
                             title = "Contribución de modalidades al Eje 1")
  print(g_contrib1)
  g_contrib2 <- fviz_contrib(res.mca, choice = "var", axes = 2, top = 10,
                             title = "Contribución de modalidades al Eje 2")
  print(g_contrib2)
  # (choice = "ind" para ver contribución de INDIVIDUOS en vez de modalidades)
  
  # ---- fviz_cos2(): gráfico de barras de COS2 -------------------------------
  # Úsalo cuando pidan "¿qué modalidades están mejor representadas en el
  # eje/plano X?".
  g_cos2_1 <- fviz_cos2(res.mca, choice = "var", axes = 1, top = 10,
                        title = "Cos2 de modalidades - Eje 1")
  print(g_cos2_1)
  g_cos2_12 <- fviz_cos2(res.mca, choice = "var", axes = 1:2, top = 10,
                         title = "Cos2 de modalidades - Plano 1-2")
  print(g_cos2_12)
  
  # ---- fviz_screeplot() / fviz_eig(): gráfico de barras de % de inercia ----
  # Útil para "justificar visualmente" cuántos ejes retener.
  g_eig <- fviz_eig(res.mca, addlabels = TRUE,
                    title = "ACM - % de inercia (bruto) por eje")
  print(g_eig)
  
} else {
  cat("\n(factoextra no está instalado; instálalo con\n",
      " install.packages('factoextra') para generar los gráficos de la\n",
      " Sección 5. Los cálculos numéricos de este script NO dependen de él.)\n")
}


##############################################################################
# SECCIÓN 6 — INTERPRETACIÓN PASO A PASO (cómo responder en el examen)
##############################################################################
#
# A continuación, guiones de respuesta tipo "plantilla" para las preguntas
# más comunes del parcial. Reemplaza los [valores] por los números reales.
#
# ---------------------------------------------------------------------------
# P: "Una modalidad tiene contribución alta, cos2 alto y coordenada
#     positiva en el Eje 1. ¿Qué significa?"
# ---------------------------------------------------------------------------
# R: Significa que esa modalidad:
#    (a) participó de forma IMPORTANTE en la construcción del Eje 1
#        (contribución > 100/K),
#    (b) está BIEN representada en ese eje (cos2 alto, su posición en el
#        mapa es confiable), y
#    (c) se ubica en el lado POSITIVO del eje, por lo que es una de las
#        modalidades que "define" ese polo del eje. Es, junto con las
#        demás modalidades del mismo lado con contribución alta, una de
#        las categorías clave para NOMBRAR/interpretar ese eje.
#
# ---------------------------------------------------------------------------
# P: "Una modalidad está cerca del origen. ¿Qué significa?"
# ---------------------------------------------------------------------------
# R: Que su perfil de respuesta es "promedio"/poco distintivo respecto a
#    las variables activas: no diferencia fuertemente a los individuos que
#    la comparten de la población general. Suele ser una modalidad
#    frecuente (masa alta) y con contribución/cos2 bajos en los primeros
#    ejes (no ayuda a explicar la estructura principal del análisis).
#
# ---------------------------------------------------------------------------
# P: "Dos modalidades están juntas en el mapa. ¿Qué significa?"
# ---------------------------------------------------------------------------
# R: Que tienden a ser elegidas por los MISMOS individuos (perfiles de
#    respuesta parecidos / co-ocurrencia frecuente). Sugiere una asociación
#    positiva entre esas dos categorías (aunque sean de variables
#    distintas).
#
# ---------------------------------------------------------------------------
# P: "Dos modalidades están en lados opuestos. ¿Qué significa?"
# ---------------------------------------------------------------------------
# R: Que representan perfiles CONTRASTANTES: rara vez son elegidas por el
#    mismo individuo. Marcan los dos "polos" (extremos) de ese eje.
#
# ---------------------------------------------------------------------------
# P: "¿Cómo se nombra un eje?"
# ---------------------------------------------------------------------------
# R: 1) Identifica las modalidades con contribución > 100/K en ese eje.
#    2) Sepáralas en grupo POSITIVO y grupo NEGATIVO según su coordenada.
#    3) Resume con una etiqueta corta la idea que opone a ambos grupos
#       (ej.: "Eje de satisfacción alta vs. baja", "Eje de canal digital
#       vs. presencial").
#    4) Verifica que las modalidades usadas tengan cos2 razonable, para
#       que la etiqueta sea confiable.
#
# ---------------------------------------------------------------------------
# P: "¿Cómo se interpreta el plano factorial (Eje 1 x Eje 2) completo?"
# ---------------------------------------------------------------------------
# R: 1) Nombra el Eje 1 y el Eje 2 por separado (paso anterior).
#    2) Describe los 4 "cuadrantes" combinando ambos ejes: qué tipo de
#       individuo/modalidad cae en cada combinación de signos (+,+), (+,-),
#       (-,+), (-,-).
#    3) Señala qué % de inercia (preferiblemente corregido con Benzécri)
#       explica ese plano en conjunto (suma de los dos ejes).
#    4) Menciona si hay modalidades mal representadas (cos2 bajo) que no
#       deben sobre-interpretarse en ese plano en particular.
#
# ---------------------------------------------------------------------------
# P: "¿Cómo se comparan dos modalidades entre sí (no solo su posición)?"
# ---------------------------------------------------------------------------
# R: Se compara: (a) su distancia en el mapa (cercanía/lejanía), (b) sus
#    respectivos cos2 en el eje/plano de interés (para saber si la
#    comparación es confiable), y (c) sus contribuciones (para saber cuál
#    de las dos "pesa" más en la estructura general). Dos modalidades
#    pueden verse cerca en el gráfico pero tener cos2 bajo -> su cercanía
#    real podría no sostenerse si se mira otro eje.
#
# ---------------------------------------------------------------------------
# P: "¿Cómo se comparan dos individuos entre sí?"
# ---------------------------------------------------------------------------
# R: Misma lógica que las modalidades: distancia en el mapa + cos2 (para
#    saber si la posición es confiable) + revisar qué modalidades tienen
#    cerca cada uno (eso indica en qué se parecen/difieren sus respuestas).
#
# ---------------------------------------------------------------------------
# P: "¿Cómo se interpreta el perfil de un individuo?"
# ---------------------------------------------------------------------------
# R: El individuo se ubica en el baricentro de las modalidades que
#    escogió. Se interpreta viendo QUÉ modalidades activas tiene cerca en
#    el mapa (esas son las que "componen" su perfil de respuesta) y con
#    qué otros individuos comparte cercanía (perfiles similares).
#
##############################################################################



##############################################################################
# SECCIÓN 7 — COMPARACIÓN ENTRE ACS Y ACM
##############################################################################
#
#  CONCEPTO                    |  ACS (CA)                    |  ACM (MCA)
#  ---------------------------------------------------------------------------
#  Nº de variables analizadas  |  2 (una tabla de contingencia)| >=2 (normalmente
#                               |                                | varias)
#  ---------------------------------------------------------------------------
#  Función FactoMineR           |  CA()                          |  MCA()
#  ---------------------------------------------------------------------------
#  Insumo de entrada            |  Tabla de contingencia (n_ij)  |  Data frame
#                               |                                | individuos x
#                               |                                | variables
#                               |                                | (factores)
#  ---------------------------------------------------------------------------
#  Matriz subyacente al SVD     |  Matriz de residuos            |  Matriz
#                               |  estandarizados Z (de la       |  disyuntiva
#                               |  tabla de contingencia)        |  completa (o,
#                               |                                | equivalente,
#                               |                                | matriz de Burt)
#  ---------------------------------------------------------------------------
#  "Filas" y "columnas"         |  Categorías fila / categorías  |  Individuos /
#                               |  columna (de las 2 variables)  |  modalidades
#                               |                                | (de TODAS las
#                               |                                | variables)
#  ---------------------------------------------------------------------------
#  Nº máx. de ejes no triviales |  min(nº filas, nº col) - 1     |  K - Q
#                               |                                | (modalidades -
#                               |                                | variables)
#  ---------------------------------------------------------------------------
#  Inercia total                |  chi2 / n                      |  (K - Q) / Q
#  ---------------------------------------------------------------------------
#  % de inercia bruto por eje   |  Interpretable directamente,   |  SUBESTIMADO
#                               |  suele ser un % razonable      |  (artefacto),
#                               |                                | requiere
#                               |                                | corrección de
#                               |                                | Benzécri
#  ---------------------------------------------------------------------------
#  Corrección de Benzécri       |  No se usa (no hace falta)     |  Se usa siempre
#                               |                                | que se reporte
#                               |                                | % de inercia
#  ---------------------------------------------------------------------------
#  Regla para elegir ejes       |  % acumulado razonable / codo  |  lambda > 1/Q
#                               |  en el screeplot               |  (inercia media)
#  ---------------------------------------------------------------------------
#  Contribución promedio        |  100 / nº categorías de esa    |  100 / K
#                               |  dimensión (fila o columna)    |  (K =
#                               |                                | modalidades
#                               |                                | activas totales)
#  ---------------------------------------------------------------------------
#  Cos2                         |  Misma fórmula e interpretación (idéntico en ambos)
#  ---------------------------------------------------------------------------
#  Distancia chi-cuadrado       |  Entre perfiles fila o columna |  Entre perfiles
#                               |                                | de individuos
#                               |                                | (usando la
#                               |                                | matriz
#                               |                                | disyuntiva)
#  ---------------------------------------------------------------------------
#  Variables/filas suplement.   |  row.sup / col.sup en CA()     |  quali.sup /
#                               |                                | quanti.sup /
#                               |                                | ind.sup en
#                               |                                | MCA()
#  ---------------------------------------------------------------------------
#  Objetos de salida             |  res$row, res$col              |  res$ind,
#                               |                                | res$var,
#                               |                                | res$quali.sup,
#                               |                                | res$quanti.sup
#  ---------------------------------------------------------------------------
#  Gráficos (factoextra)        |  fviz_ca_row(), fviz_ca_col(), |  fviz_mca_ind(),
#                               |  fviz_ca_biplot()               |  fviz_mca_var(),
#                               |                                | fviz_mca_biplot()
#
##############################################################################



##############################################################################
# SECCIÓN 8 — CHULETA FINAL (léela en 2 minutos antes de entrar)
##############################################################################
#
#  DATOS BÁSICOS
#    Q = nº de variables ACTIVAS
#    K = nº TOTAL de modalidades activas (sumando modalidades de cada var.)
#    n = nº de individuos activos
#
#  FÓRMULAS RÁPIDAS
#    Inercia total ACM        = (K - Q) / Q
#    Nº máx. de ejes          = K - Q
#    Inercia media (corte)    = 1 / Q
#    Contrib. promedio modal. = 100 / K
#    Contrib. promedio indiv. = 100 / n
#
#    cos2_alpha(i)      = coord_i,alpha^2 / suma_(TODOS los ejes) coord_i^2
#    contrib_alpha(i)   = masa_i * coord_i,alpha^2 / lambda_alpha   (x100=%)
#
#    Benzécri (solo si lambda_alpha > 1/Q):
#      lambda_corr = ((Q/(Q-1))^2) * (lambda_alpha - 1/Q)^2
#      % corregido = lambda_corr / suma(lambda_corr de ejes retenidos) *100
#
#  QUÉ MIRAR PRIMERO EN UNA SALIDA DE MCA()
#    1. res.mca$eig                  -> autovalores y % inercia (bruto)
#    2. Calcular 1/Q y comparar con cada lambda -> ¿qué ejes son relevantes?
#    3. Aplicar benzecir() para el % de inercia REAL (corregido)
#    4. res.mca$var$coord/cos2/contrib -> interpretar modalidades
#    5. res.mca$ind$coord/cos2/contrib -> interpretar individuos
#    6. res.mca$quali.sup             -> apoyo para nombrar los ejes
#
#  CÓMO RESPONDER EN EL EXAMEN (checklist)
#    - ¿Piden "importancia de la modalidad en el eje"?  -> CONTRIBUCIÓN
#      (compara contra 100/K)
#    - ¿Piden "qué tan bien representada está"?          -> COS2
#      (compara contra un umbral, ej. 0.5)
#    - ¿Piden "cuánta inercia explica el análisis/eje"?  -> % CORREGIDO
#      DE BENZÉCRI (no el bruto)
#    - ¿Piden "cuántos ejes interpretar"?                 -> lambda > 1/Q
#    - ¿Piden "qué significa que estén juntas/opuestas"?  -> asociación
#      positiva (juntas) o perfiles contrastantes (opuestas)
#    - ¿Piden ubicar una variable suplementaria?           -> v.test
#      (|v.test| > 2 = significativo)
#
#  ERRORES COMUNES A EVITAR
#    - Reportar el % de inercia BRUTO de res.mca$eig como si fuera la
#      calidad real del análisis (siempre corrige con Benzécri en ACM).
#    - Confundir cos2 (calidad de representación) con contribución
#      (peso en la formación del eje): NO son lo mismo.
#    - Interpretar el SIGNO de una coordenada como "positivo = bueno" o
#      "negativo = malo": el signo es arbitrario, solo importa la posición
#      RELATIVA (mismo lado = parecidos, lado opuesto = contrastantes).
#    - Olvidar que las variables suplementarias NO tienen contribución
#      (no participan en formar los ejes), solo se proyectan.
#    - Usar la fórmula de inercia total del ACS (chi2/n) en vez de la de
#      ACM ((K-Q)/Q) — son distintas.
#    - Usar min(filas,columnas)-1 para el nº máximo de ejes (esa es la
#      regla del ACS); en ACM es K - Q.
#
##############################################################################

cat("\n\nListo. Revisa la consola arriba: si la Sección 4 corrió sin error\n",
    "y entiendes cada salida (eig, var$coord/cos2/contrib, ind, quali.sup),\n",
    "estás listo para el parcial de ACM. ¡Éxitos!\n")