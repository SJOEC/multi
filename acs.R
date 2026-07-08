##############################################################################
# ANÁLISIS DE CORRESPONDENCIAS SIMPLE (ACS) — GUÍA COMPLETA PARA EL PARCIAL
# Basado en el resumen del profesor (los 12 puntos del tablero)
##############################################################################
#
# CÓMO USAR ESTE ARCHIVO EL DÍA DEL PARCIAL:
#   - Sección 1: teoría + fórmulas, en el MISMO orden que el tablero (1 a 12).
#   - Sección 2: acs_manual(N) -> hace TODO el análisis a mano (sin paquetes)
#                a partir de una tabla de contingencia N. Sirve para entender
#                y para verificar cuentas.
#   - Sección 3: FUNCIONES EXPRÉS. Son las que más te sirven en el parcial,
#                porque el profe casi siempre te da NÚMEROS SUELTOS
#                (una coordenada, una masa, un lambda) y te pide cos2,
#                contribución, % de inercia, distancia chi2, o la proyección
#                de una fila/columna suplementaria. No necesitas la tabla
#                completa para usarlas.
#   - Sección 4: ejemplo numérico completo de punta a punta, comparado
#                con FactoMineR::CA() para que veas que cuadra.
#   - Sección 5: reproduce EXACTAMENTE los 3 cálculos que aparecen en las
#                fotos del tablero (cos2 = 0.8950, contrib = 45.16%,
#                r_Privado,1 = 0.019) usando solo las funciones exprés.
#   - Sección 6: "chuleta" (cheat sheet) en texto plano, para leer rápido.
#
##############################################################################



##############################################################################
# SECCIÓN 1 — TEORÍA, EN EL ORDEN DEL TABLERO (puntos 1 a 12)
##############################################################################
#
# NOTACIÓN
#   N (o G)   : tabla de contingencia, tamaño I x J, entradas n_ij
#   n         : total de observaciones = suma de todo N
#   F         : tabla de frecuencias relativas, f_ij = n_ij / n
#   f_i.      : masa de la fila i  = suma_j f_ij   (perfil marginal fila)
#   f_.j      : masa de la columna j = suma_i f_ij (perfil marginal columna)
#
# --- (1) Tabla de contingencia --------------------------------------------
#   G = [n_ij], tamaño IxJ.  suma_i suma_j n_ij = n
#
# --- (2) Tabla de frecuencias relativas F ----------------------------------
#   f_ij = n_ij / n
#   f_i. = (1/n) * suma_j n_ij        <- masa fila i (centroide filas)
#   f_.j = (1/n) * suma_i n_ij        <- masa columna j (centroide columnas)
#
# --- (3) Principio de independencia ----------------------------------------
#   Si filas y columnas fueran independientes:  f_ij = f_i. * f_.j
#
#   (3.1) Perfil FILA:    f_ij / f_i.     (sumado en j da 1; bajo independencia = f_.j)
#   (3.2) Perfil COLUMNA: f_ij / f_.j     (sumado en i da 1; bajo independencia = f_i.)
#
# --- (4) Distancia chi-cuadrado --------------------------------------------
#   Entre dos FILAS i, i':
#     d²(i,i') = suma_j (1/f_.j) * ( f_ij/f_i. - f_i'j/f_i'. )²
#
#   Entre dos COLUMNAS j, j':
#     d²(j,j') = suma_i (1/f_i.) * ( f_ij/f_.j - f_ij'/f_.j' )²
#
#   Ojo: se pondera por el INVERSO de la masa de la variable que NO se
#   está comparando (si comparo filas, peso 1/f_.j; si comparo columnas,
#   peso 1/f_i.). Es la distancia chi2 clásica de perfiles.
#
# --- (5) Matrices diagonales -----------------------------------------------
#   D_I = diag(f_i.)   tamaño IxI
#   D_J = diag(f_.j)   tamaño JxJ
#   En forma matricial:
#     perfiles fila    = D_I^{-1} %*% F
#     perfiles columna = F %*% D_J^{-1}
#
# --- (6) Matriz de residuos estandarizados (matriz centrada y
#         estandarizada respecto a la independencia) ------------------------
#     Z_ij = ( f_ij - f_i.*f_.j ) / sqrt( f_i. * f_.j )
#   En forma matricial:
#     Z = D_I^{-1/2} %*% (F - f_i. %*% t(f_.j)) %*% D_J^{-1/2}
#
# --- (7) Descomposición en valores singulares (TDVS / SVD) -----------------
#     Z = U %*% Λ^{1/2} %*% t(V)
#   con U'U = I, V'V = I,  Λ^{1/2} = diag(valores singulares, decrecientes)
#     U   -> dirección en el espacio FILA
#     V^T -> dirección en el espacio COLUMNA
#     Λ^{1/2} -> importancia de cada eje (valores singulares)
#   Los AUTOVALORES (inercias de cada eje) son:  λ_α = (valor singular_α)²
#
# --- (8) Importancia de los ejes / inercia ----------------------------------
#     % Eje α = λ_α / suma_{α'=1}^{min(I,J)-1} λ_α'
#     suma_i suma_j Z_ij² = χ² / n = INERCIA TOTAL = suma de TODOS los λ_α
#   (n° máximo de ejes no triviales = min(I,J) - 1)
#
# --- (9) Coordenadas principales --------------------------------------------
#     Coordenadas FILAS:    F_coord = D_I^{-1/2} %*% U %*% Λ^{1/2}
#     Coordenadas COLUMNAS: C_coord = D_J^{-1/2} %*% V %*% Λ^{1/2}
#   (equivalente a lo que FactoMineR llama res$row$coord y res$col$coord)
#
#   COORDENADAS ESTÁNDAR (sin multiplicar por Λ^{1/2}), útiles para
#   proyectar variables suplementarias:
#     X_estandar (filas)    = D_I^{-1/2} %*% U       (= F_coord dividido entre el valor singular de cada eje)
#     Y_estandar (columnas) = D_J^{-1/2} %*% V       (= C_coord dividido entre el valor singular de cada eje)
#
# --- (10) Cosenos al cuadrado (calidad de representación) ------------------
#   Para la categoría i, en el eje beta:
#     cos²_beta(i) = r_i,beta² / suma_{alpha'} r_i,alpha'²
#   El denominador es la distancia² TOTAL del punto i al centroide
#   (sumando TODOS los ejes, no solo los que graficaste). Idéntico para
#   columnas. Interpretación: qué % de la "distancia total" del punto
#   al centro queda explicada por ESE eje. Va de 0 a 1 (o "% de calidad").
#
# --- (11) Contribuciones -----------------------------------------------------
#   Cuánto "pesa" cada categoría en la construcción del eje (al revés del
#   cos2: aquí sí importa la masa de la categoría).
#     C_alpha(i) = f_i. * r_i,alpha² / λ_alpha        (fila)
#     C_alpha(j) = f_.j * r_j,alpha² / λ_alpha        (columna)
#   Se multiplica por 100 para dar en %. Para cada EJE, la suma de las
#   contribuciones de TODAS las filas = 100% (y lo mismo para columnas).
#
# --- (12) Variables suplementarias ------------------------------------------
#   Una fila (o columna) suplementaria NO participa en el cálculo de los
#   ejes, pero se puede proyectar sobre ellos ya calculados usando la
#   fórmula de transición (baricéntrica):
#
#     r_(S,alpha) = (1/sqrt(λ_alpha)) * suma_j ( f_Sj / f_S. ) * Y_(j,alpha)
#
#   donde:
#     f_Sj/f_S.   = perfil PROPIO de la fila suplementaria (suma 1 en j)
#     Y_(j,alpha) = COORDENADA ESTÁNDAR (no la principal) de la columna j
#                   en el eje alpha (= C_coord[j,alpha] / sqrt(λ_alpha))
#
#   Forma equivalente usando coordenadas PRINCIPALES de columna (Γ):
#     r_(S,alpha) = (1/λ_alpha) * suma_j ( f_Sj/f_S. ) * Γ_(j,alpha)
#
#   (para una columna suplementaria es análogo, cambiando filas <-> columnas)
#
##############################################################################



##############################################################################
# SECCIÓN 2 — FUNCIÓN COMPLETA: ACS "A MANO" (sin paquetes)
##############################################################################
# Recibe una tabla de contingencia N (matriz de conteos, filas = categorías
# fila, columnas = categorías columna) y devuelve TODO: perfiles, distancias
# chi2, matriz Z, SVD, coordenadas, cos2, contribuciones e inercia.

acs_manual <- function(N, dimnames_ok = TRUE) {
  
  N <- as.matrix(N)
  n <- sum(N)
  
  # (2) tabla de frecuencias relativas y masas
  F  <- N / n
  fi <- rowSums(F)          # f_i.  (masas fila)
  fj <- colSums(F)          # f_.j  (masas columna)
  
  # (3) tabla esperada bajo independencia (para comparar / chi2 clásico)
  F_indep <- outer(fi, fj)
  chi2    <- n * sum((F - F_indep)^2 / F_indep)
  
  # (3.1) / (3.2) perfiles
  perfil_fila <- F / fi                 # cada fila suma 1
  perfil_col  <- sweep(F, 2, fj, "/")   # cada columna suma 1
  
  # (5) matrices diagonales D_I^{-1/2}, D_J^{-1/2}
  Di_mih <- diag(1/sqrt(fi), nrow = length(fi))
  Dj_mih <- diag(1/sqrt(fj), nrow = length(fj))
  
  # (6) matriz de residuos estandarizados Z
  Z <- Di_mih %*% (F - F_indep) %*% Dj_mih
  
  # (7) SVD:  Z = U D V^T
  sv <- svd(Z)
  k  <- min(nrow(N), ncol(N)) - 1        # número de ejes no triviales
  U  <- sv$u[, 1:k, drop = FALSE]
  V  <- sv$v[, 1:k, drop = FALSE]
  d  <- sv$d[1:k]                        # valores singulares
  lambda <- d^2                          # AUTOVALORES = inercia de cada eje
  
  # (8) inercia total y % por eje
  inercia_total <- sum(lambda)           # = chi2 / n
  pct_inercia   <- lambda / inercia_total * 100
  
  # (9) coordenadas principales
  F_coord <- Di_mih %*% U %*% diag(d, nrow = k)   # filas
  C_coord <- Dj_mih %*% V %*% diag(d, nrow = k)   # columnas
  
  # coordenadas ESTÁNDAR (para proyectar suplementarias)
  F_std <- Di_mih %*% U                           # filas
  C_std <- Dj_mih %*% V                           # columnas
  
  # (10) cos2 (calidad de representación) fila y columna
  dist2_fila <- rowSums(F_coord^2)   # distancia^2 total de cada fila al centro
  dist2_col  <- rowSums(C_coord^2)
  cos2_fila  <- sweep(F_coord^2, 1, dist2_fila, "/")
  cos2_col   <- sweep(C_coord^2, 1, dist2_col,  "/")
  
  # (11) contribuciones fila y columna (en %)
  contrib_fila <- sweep(sweep(F_coord^2, 1, fi, "*"), 2, lambda, "/") * 100
  contrib_col  <- sweep(sweep(C_coord^2, 1, fj, "*"), 2, lambda, "/") * 100
  
  nom_ejes <- paste0("Eje", 1:k)
  if (dimnames_ok) {
    rn <- rownames(N); cn <- colnames(N)
    if (is.null(rn)) rn <- paste0("Fila", 1:nrow(N))
    if (is.null(cn)) cn <- paste0("Col",  1:ncol(N))
    dimnames(F_coord) <- dimnames(F_std) <- dimnames(cos2_fila) <-
      dimnames(contrib_fila) <- list(rn, nom_ejes)
    dimnames(C_coord) <- dimnames(C_std) <- dimnames(cos2_col) <-
      dimnames(contrib_col) <- list(cn, nom_ejes)
    names(fi) <- rn; names(fj) <- cn
  }
  
  list(
    n = n, F = F, fi = fi, fj = fj, F_indep = F_indep, chi2 = chi2,
    perfil_fila = perfil_fila, perfil_col = perfil_col,
    Z = Z, U = U, V = V, d = d, lambda = lambda,
    inercia_total = inercia_total, pct_inercia = pct_inercia,
    row = list(coord = F_coord, std = F_std, cos2 = cos2_fila, contrib = contrib_fila),
    col = list(coord = C_coord, std = C_std, cos2 = cos2_col,  contrib = contrib_col)
  )
}


# ---- distancia chi-cuadrado entre dos filas o dos columnas (punto 4) ------
dist_chi2_filas <- function(perfil_fila_i, perfil_fila_iprime, masas_col) {
  # perfil_fila_i, perfil_fila_iprime: vectores f_ij/f_i. (uno por columna j)
  # masas_col: vector f_.j
  sum((perfil_fila_i - perfil_fila_iprime)^2 / masas_col)
}

dist_chi2_columnas <- function(perfil_col_j, perfil_col_jprime, masas_fila) {
  sum((perfil_col_j - perfil_col_jprime)^2 / masas_fila)
}



##############################################################################
# SECCIÓN 3 — FUNCIONES EXPRÉS PARA EL PARCIAL
# (uso solo con los números que te dé la pregunta, sin la tabla completa)
##############################################################################

# ---- (10) cos2 a partir de las coordenadas de un punto en TODOS los ejes --
# Ej: "la fila Estudiantes tiene coordenada 0.5081 en el eje 1 y 0.1740 en
#      el eje 2. Halle el cos2 en el eje 1"
cos2_exprés <- function(coord_eje_deseado, coords_todos_los_ejes) {
  # coords_todos_los_ejes debe INCLUIR coord_eje_deseado dentro del vector
  coord_eje_deseado^2 / sum(coords_todos_los_ejes^2)
}

# ---- (11) contribución de una categoría a un eje --------------------------
# Ej: "Docentes tiene masa f_i.=0.5, coordenada 0.3473 en el eje 1,
#      y lambda_1 = 0.1335. Halle la contribución (%)"
contrib_exprés <- function(masa, coord_eje, lambda_eje, en_porcentaje = TRUE) {
  val <- masa * coord_eje^2 / lambda_eje
  if (en_porcentaje) val * 100 else val
}

# ---- (8) % de inercia de un eje, dado el vector completo de lambdas -------
pct_inercia_exprés <- function(lambda_eje, todos_los_lambda) {
  lambda_eje / sum(todos_los_lambda) * 100
}

# ---- inercia total = chi2/n  (y viceversa) --------------------------------
inercia_total_desde_chi2 <- function(chi2, n) chi2 / n
chi2_desde_inercia        <- function(inercia_total, n) inercia_total * n

# ---- (4) distancia chi2 dando directamente los perfiles como vectores -----
dist_chi2_exprés <- function(perfil_1, perfil_2, masas_ponderacion) {
  sum((perfil_1 - perfil_2)^2 / masas_ponderacion)
}

# ---- (12) proyección de una fila (o columna) suplementaria ----------------
# Versión con COORDENADAS ESTÁNDAR de columna (Y_j,alpha):
proy_suplementaria_std <- function(perfil_S, coords_estandar_col, lambda_alpha) {
  # perfil_S: vector f_Sj/f_S. (debe sumar 1)
  # coords_estandar_col: Y_j,alpha para cada columna j, EN EL MISMO ORDEN
  (1 / sqrt(lambda_alpha)) * sum(perfil_S * coords_estandar_col)
}

# Versión con COORDENADAS PRINCIPALES de columna (Γ_j,alpha) — equivalente:
proy_suplementaria_principal <- function(perfil_S, coords_principales_col, lambda_alpha) {
  (1 / lambda_alpha) * sum(perfil_S * coords_principales_col)
}
# Nota: coord_estandar = coord_principal / sqrt(lambda)  -> por eso ambas dan lo mismo.



##############################################################################
# SECCIÓN 4 — EJEMPLO NUMÉRICO COMPLETO, DE PUNTA A PUNTA
# (para comprobar que acs_manual() da lo mismo que FactoMineR::CA())
##############################################################################

cat("\n\n============ SECCIÓN 4: EJEMPLO COMPLETO ============\n")

# Tabla de contingencia de juguete: filas = tipo de personal,
# columnas = dedicación (inventada, solo para validar el código)
N_ej <- matrix(
  c(45, 10, 25,
    15, 40, 12,
    8,  22, 30),
  nrow = 3, byrow = TRUE,
  dimnames = list(
    c("Docentes", "Estudiantes", "Administrativos"),
    c("TiempoCompleto", "MedioTiempo", "PorHoras")
  )
)
print(N_ej)

res <- acs_manual(N_ej)

cat("\n--- Autovalores (lambda) e inercia ---\n")
print(round(res$lambda, 4))
cat("Inercia total (= chi2/n):", round(res$inercia_total, 4), "\n")
cat("% de inercia por eje:\n")
print(round(res$pct_inercia, 2))

cat("\n--- Coordenadas de FILAS (principales) ---\n")
print(round(res$row$coord, 4))
cat("\n--- cos2 de FILAS ---\n")
print(round(res$row$cos2, 4))
cat("\n--- Contribuciones de FILAS (%) ---\n")
print(round(res$row$contrib, 2))
cat("(la suma por columna/eje debe dar 100)\n")
print(round(colSums(res$row$contrib), 2))

cat("\n--- Coordenadas de COLUMNAS (principales) ---\n")
print(round(res$col$coord, 4))
cat("\n--- cos2 de COLUMNAS ---\n")
print(round(res$col$cos2, 4))
cat("\n--- Contribuciones de COLUMNAS (%) ---\n")
print(round(res$col$contrib, 2))

# ---- comparación con FactoMineR::CA() -------------------------------------
if (requireNamespace("FactoMineR", quietly = TRUE)) {
  library(FactoMineR)
  ca_fm <- CA(N_ej, graph = FALSE)
  
  cat("\n\n--- Comparación con FactoMineR::CA() ---\n")
  cat("Coordenadas filas (FactoMineR):\n"); print(round(ca_fm$row$coord, 4))
  cat("Coordenadas filas (manual)    :\n"); print(round(res$row$coord, 4))
  
  cat("\ncos2 filas (FactoMineR):\n"); print(round(ca_fm$row$cos2, 4))
  cat("cos2 filas (manual)    :\n"); print(round(res$row$cos2, 4))
  
  cat("\nContrib filas (FactoMineR, %):\n"); print(round(ca_fm$row$contrib, 2))
  cat("Contrib filas (manual, %)    :\n"); print(round(res$row$contrib, 2))
  
  cat("\nEigenvalues FactoMineR:\n"); print(round(ca_fm$eig[,1], 4))
  cat("Lambda manual:\n"); print(round(res$lambda, 4))
} else {
  cat("\n(FactoMineR no está instalado en este equipo; instálalo con\n",
      " install.packages('FactoMineR') si quieres comparar. La función\n",
      " acs_manual() de este archivo NO depende de FactoMineR.)\n")
}



##############################################################################
# SECCIÓN 5 — REPRODUCIENDO LOS CÁLCULOS EXACTOS DEL TABLERO DEL PROFE
# (usando SOLO las funciones exprés de la Sección 3, tal como te tocará
#  en el parcial: te dan números sueltos, no la tabla completa)
##############################################################################

cat("\n\n============ SECCIÓN 5: verificación contra el tablero ============\n")

# --- cos2_1(Estudiantes) = 0.5081^2 / (0.5081^2 + 0.1740^2) = 0.8950 -------
cos2_estud <- cos2_exprés(0.5081, c(0.5081, 0.1740))
cat("cos2_1(Estudiantes) =", round(cos2_estud, 4), " (tablero: 0.8950)\n")

# --- cos2_2(TC) = 0.03832^2 / (0.03832^2 + 0.45039^2) = 0.0071 ------------
cos2_tc <- cos2_exprés(0.03832, c(0.03832, 0.45039))
cat("cos2_2(TC)          =", round(cos2_tc, 4), " (tablero: 0.0071)\n")

# --- Contribución de Docentes al eje 1: masa 0.5, coord 0.3473, lambda 0.1335
contrib_docentes <- contrib_exprés(masa = 0.5, coord_eje = 0.3473, lambda_eje = 0.1335)
cat("C_1(Docentes)       =", round(contrib_docentes, 2), "% (tablero: 45.16%)\n")

# --- Proyección de la fila suplementaria "Privado" en el eje 1 -------------
# perfil propio de Privado (suma ~1): 0.22, 0.111, 0.1481, 0.518
perfil_privado <- c(0.22, 0.111, 0.1481, 0.518)
coords_estandar_col <- c(-0.45, 0.34, 0.58, -0.034)   # Y_j,1 de cada columna
r_privado_1 <- proy_suplementaria_std(perfil_privado, coords_estandar_col, lambda_alpha = 0.1335)
cat("r_(Privado,1)       =", round(r_privado_1, 3), " (tablero: 0.019)\n")



##############################################################################
# SECCIÓN 6 — CHULETA RÁPIDA (léela en 30 segundos antes de entrar)
##############################################################################
#
#  f_ij = n_ij/n            f_i. = masa fila i        f_.j = masa columna j
#
#  PERFIL FILA    = f_ij / f_i.        PERFIL COLUMNA = f_ij / f_.j
#
#  DIST. CHI2 (filas i,i')   = sum_j (perfil_i - perfil_i')^2 / f_.j
#  DIST. CHI2 (columnas j,j')= sum_i (perfil_j - perfil_j')^2 / f_i.
#
#  Z_ij = (f_ij - f_i.f_.j) / sqrt(f_i. f_.j)      -> SVD: Z = U Λ^1/2 V'
#
#  λ_alpha = (valor singular_alpha)^2 = INERCIA del eje alpha
#  INERCIA TOTAL = chi2/n = sum(λ_alpha) = sum(Z_ij^2)
#  % EJE alpha = λ_alpha / sum(todos los λ)
#
#  COORD. PRINCIPAL fila  = D_I^{-1/2} U Λ^{1/2}
#  COORD. PRINCIPAL col   = D_J^{-1/2} V Λ^{1/2}
#  COORD. ESTÁNDAR        = igual pero SIN multiplicar por Λ^{1/2}
#                            (o dividir la principal entre sqrt(λ))
#
#  COS2_alpha(punto i)  = coord_i,alpha^2 / SUMA_(TODOS los ejes) coord_i^2
#      -> "qué tan bien representado está el punto EN ESE eje"
#      -> el denominador usa TODOS los ejes, no solo los 2 que graficas
#
#  CONTRIB_alpha(punto i) = masa_i * coord_i,alpha^2 / λ_alpha   (x100 = %)
#      -> "cuánto pesó el punto i en formar ese eje"
#      -> por cada eje, la suma de contrib. de TODAS las filas = 100%
#
#  SUPLEMENTARIA (fila S, sobre columnas ya calculadas):
#    r_(S,alpha) = (1/sqrt(λ_alpha)) * sum_j (f_Sj/f_S.) * Y_j,alpha
#    Y_j,alpha = coordenada ESTÁNDAR (no principal) de la columna j
#
#  TRUCOS PARA EL PARCIAL:
#   - Si te dan coord. en varios ejes y piden cos2 de UNO: eleva todas al
#     cuadrado, súmalas, y divide la del eje pedido entre esa suma.
#   - Si te dan masa + coord + lambda y piden contribución: multiplica
#     masa * coord^2, divide entre lambda, multiplica por 100.
#   - cos2 y contribución NO son lo mismo: cos2 mide qué tan bien
#     representado está el punto; contribución mide cuánto influyó el
#     punto en crear el eje (pesa la masa, no la calidad).
#   - Un perfil (fila o columna) SIEMPRE suma 1 cuando lo armas bien.
#     Si te piden "el perfil de la fila S" y las proporciones que te dan
#     no suman 1, revisa si en realidad son f_Sj (sin dividir por f_S.).
#
##############################################################################

cat("\n\nListo. Revisa la consola arriba: si las secciones 4 y 5 corrieron\n",
    "sin error y los números de la Sección 5 coinciden con los del\n",
    "tablero, las fórmulas están bien implementadas. ¡Éxitos en el parcial!\n")
