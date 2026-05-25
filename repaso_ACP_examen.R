# =============================================================================
#  REPASO COMPLETO ACP – EXAMEN
#  Basado en: Laboratorio Pre-Parcial (Corzo & Babativa)
#  Cubre: cálculo manual + FactoMineR + interpretación
# =============================================================================

library(pacman)
p_load(FactoMineR, factoextra, corrplot, tidyverse, haven)


# =============================================================================
# BLOQUE 1: ACP MANUAL DESDE MATRIZ DE COVARIANZAS (Ejercicio 1)
# =============================================================================
# Dado:  Σ = [5, 2; 2, 2]
# Pasos: valores propios → vectores propios → componentes → varianza explicada

Sigma <- matrix(c(5, 2,
                  2, 2), nrow = 2, byrow = TRUE)

# --- 1.1 Valores y vectores propios ---
eigen_S <- eigen(Sigma)
lambda  <- eigen_S$values   # valores propios (ordenados de mayor a menor)
E       <- eigen_S$vectors  # columnas = vectores propios

cat("=== VALORES PROPIOS (Σ) ===\n")
print(lambda)
cat("\n=== VECTORES PROPIOS (Σ) ===\n")
print(round(E, 4))

# --- 1.2 Varianza total y proporción explicada ---
var_total <- sum(lambda)            # = traza(Σ)
prop_Z1   <- lambda[1] / var_total  # proporción de Z1
prop_Z2   <- lambda[2] / var_total

cat("\nVarianza total:", var_total)
cat("\n% explicado por Z1:", round(prop_Z1 * 100, 2), "%")
cat("\n% explicado por Z2:", round(prop_Z2 * 100, 2), "%\n")

# --- 1.3 Ecuaciones de las componentes ---
# Z1 = e11*X1 + e21*X2,   Z2 = e12*X1 + e22*X2
cat("\nZ1 =", round(E[1,1],4), "* X1 +", round(E[2,1],4), "* X2\n")
cat("Z2 =", round(E[1,2],4), "* X1 +", round(E[2,2],4), "* X2\n")

# --- 1.4 Matriz de correlación R desde Σ ---
D_inv <- diag(1 / sqrt(diag(Sigma)))   # D^{-1/2}
R     <- D_inv %*% Sigma %*% D_inv
cat("\n=== MATRIZ DE CORRELACIÓN R ===\n")
print(round(R, 4))

# --- 1.5 ACP desde R ---
eigen_R  <- eigen(R)
lambda_R <- eigen_R$values
E_R      <- eigen_R$vectors

cat("\n=== VALORES PROPIOS (R) ===\n")
print(lambda_R)
cat("% explicado por Z1 (desde R):", round(lambda_R[1] / sum(lambda_R) * 100, 2), "%\n")

# NOTA CLAVE: Las componentes desde Σ y desde R generalmente NO son iguales.
# Desde Σ: ACP no normado (variables en su escala original).
# Desde R: ACP normado (variables estandarizadas). Se recomienda cuando
#           las variables tienen escalas distintas.

# --- 1.6 Correlación entre variables y componentes principales ---
# ρ(Xᵢ, Zⱼ) = eᵢⱼ * sqrt(λⱼ) / sqrt(σᵢᵢ)
# donde eᵢⱼ es el i-ésimo elemento del j-ésimo vector propio

rho_X1_Z1 <- E[1,1] * sqrt(lambda[1]) / sqrt(Sigma[1,1])
rho_X1_Z2 <- E[1,2] * sqrt(lambda[2]) / sqrt(Sigma[1,1])
rho_X2_Z1 <- E[2,1] * sqrt(lambda[1]) / sqrt(Sigma[2,2])
rho_X2_Z2 <- E[2,2] * sqrt(lambda[2]) / sqrt(Sigma[2,2])

cat("\n=== CORRELACIONES ρ(Xᵢ, Zⱼ) ===\n")
cat("ρ(X1, Z1) =", round(rho_X1_Z1, 4), "\n")
cat("ρ(X1, Z2) =", round(rho_X1_Z2, 4), "\n")
cat("ρ(X2, Z1) =", round(rho_X2_Z1, 4), "\n")
cat("ρ(X2, Z2) =", round(rho_X2_Z2, 4), "\n")

# Verificación: ρ(Xi,Z1)² + ρ(Xi,Z2)² debe = comunalidad (≤ 1)
cat("Comunalidad X1:", round(rho_X1_Z1^2 + rho_X1_Z2^2, 4), "\n")
cat("Comunalidad X2:", round(rho_X2_Z1^2 + rho_X2_Z2^2, 4), "\n")

# --- 1.7 Contribución de cada variable a la primera componente ---
# Contribución = (eᵢ₁)² × 100   [si ACP desde R; todas las var. tienen var=1]
# Desde Σ: contribución = (eᵢ₁)² * λ₁ / σᵢᵢ  ... pero la más estándar es:
# contrib_i = eᵢ₁² * 100  (pesos del vector propio al cuadrado, en %)

contrib_var_Z1 <- (E[,1]^2) * 100
cat("\n=== CONTRIBUCIÓN DE VARIABLES A Z1 (Σ) ===\n")
cat("X1:", round(contrib_var_Z1[1], 2), "%\n")
cat("X2:", round(contrib_var_Z1[2], 2), "%\n")


# =============================================================================
# BLOQUE 2: ACP DESDE MATRIZ DE CORRELACIONES DADA (Ejercicio 2 – Seguridad)
# =============================================================================
# Matriz de correlación dada + valores y vectores propios dados

R_seg <- matrix(c(1.0000, 0.7571, 0.7792, 0.5500,
                  0.7571, 1.0000, 0.6684, 0.6017,
                  0.7792, 0.6684, 1.0000, 0.3207,
                  0.5500, 0.6017, 0.3207, 1.0000),
                nrow = 4, byrow = TRUE)

# Valores propios (λ4 se obtiene porque la suma debe = p = 4)
lambdas_seg <- c(2.855, 0.721, 0.253, NA)
lambdas_seg[4] <- 4 - sum(lambdas_seg, na.rm = TRUE)
cat("\n=== EJERCICIO 2: λ4 ===\n")
cat("λ4 =", lambdas_seg[4], "\n")

# Vectores propios dados
E_seg <- matrix(c( 0.55, -0.16,  0.35,  0.74,
                   0.54,  0.06, -0.84,  0.02,
                   0.49, -0.56,  0.26, -0.61,
                   0.42,  0.81,  0.31, -0.28),
                nrow = 4, byrow = TRUE)

# --- 2.1 Primera componente principal ---
cat("\nZ1 =", paste(round(E_seg[,1], 2), c("X1","X2","X3","X4"), sep="*", collapse=" + "), "\n")

# --- 2.2 % varianza explicada ---
p <- 4
cat("\n% varianza de cada componente:\n")
print(round(lambdas_seg / p * 100, 2))
cat("% acumulado:\n")
print(round(cumsum(lambdas_seg) / p * 100, 2))

# --- 2.3 Correlación entre variable y componente (ACP normado) ---
# ρ(Xᵢ, Zⱼ) = eᵢⱼ * sqrt(λⱼ)   [solo válido cuando se parte de R]
rho_X3_Z2 <- E_seg[3, 2] * sqrt(lambdas_seg[2])
cat("\nρ(X3, Z2) =", round(rho_X3_Z2, 4), "\n")

# Correlación entre componentes: siempre = 0 (son ortogonales)
cat("ρ(Z1, Z2) = 0  [componentes son ORTOGONALES por definición]\n")

# --- 2.4 Contribuciones de variables a cada componente ---
# contrib_ij = (eᵢⱼ² / λⱼ) × 100   [en FactoMineR]
# O bien: eᵢⱼ² × 100  si interpretamos como "peso relativo"
contrib_seg <- matrix(NA, nrow = 4, ncol = 4)
for(j in 1:4){
  contrib_seg[, j] <- (E_seg[, j]^2 / lambdas_seg[j]) * 100
}
colnames(contrib_seg) <- paste0("Z", 1:4)
rownames(contrib_seg) <- c("X1","X2","X3","X4")
cat("\n=== CONTRIBUCIONES (%) VARIABLES → COMPONENTES ===\n")
print(round(contrib_seg, 2))
# Suma por columna debe = 100
cat("Sumas por columna:\n"); print(round(colSums(contrib_seg), 1))


# =============================================================================
# BLOQUE 3: ACP NORMADO MANUAL – DATOS REALES (Ejercicio 3 – Corporaciones)
# =============================================================================

empresas <- c("General Motors","Ford","Exxon","IBM","General Electric",
              "Mobil","Philip Morris","Chrysler","Du Pont","Texaco")
ventas    <- c(126974, 96933, 86656, 63438, 55264, 50976, 39069, 36156, 35209, 32416)
ganancias <- c(4224,   3835,  3510,  3758,  3939,  1809,  2946,   359,  2480,  2413)

datos_corp <- data.frame(ventas, ganancias, row.names = empresas)

# --- 3.1 Estandarizar (ACP normado = desde R) ---
datos_std <- scale(datos_corp)   # media=0, sd=1

# --- 3.2 Matriz de correlación ---
R_corp <- cor(datos_corp)
cat("\n=== EJERCICIO 3: MATRIZ DE CORRELACIÓN ===\n")
print(round(R_corp, 4))

# --- 3.3 Descomposición espectral de R ---
eigen_corp  <- eigen(R_corp)
lambda_corp <- eigen_corp$values
E_corp      <- eigen_corp$vectors
cat("\nValores propios:\n"); print(round(lambda_corp, 4))
cat("% varianza:\n"); print(round(lambda_corp / sum(lambda_corp) * 100, 2))

# --- 3.4 Coordenadas de individuos sobre las componentes ---
# Coord_i = datos_std %*% E    [scores / puntuaciones]
scores_corp <- datos_std %*% E_corp
rownames(scores_corp) <- empresas
colnames(scores_corp) <- c("Z1","Z2")
cat("\n=== COORDENADAS EN PLANO FACTORIAL ===\n")
print(round(scores_corp, 4))
cat("\nTexaco: Z1 =", round(scores_corp["Texaco","Z1"],4),
    "  Z2 =", round(scores_corp["Texaco","Z2"],4), "\n")

# --- 3.5 Correlación variable–componente (cargas / loadings) ---
# ρ(Xᵢ, Zⱼ) = eᵢⱼ * sqrt(λⱼ)
loadings_corp <- t(t(E_corp) * sqrt(lambda_corp))
rownames(loadings_corp) <- c("ventas","ganancias")
colnames(loadings_corp) <- c("Z1","Z2")
cat("\n=== CORRELACIONES VAR–COMP (loadings) ===\n")
print(round(loadings_corp, 4))
cat("ρ(ventas, Z1) =", round(loadings_corp["ventas","Z1"], 4), "\n")

# --- 3.6 Contribuciones de variables (%) ---
# contrib_var_ij = (eᵢⱼ² / λⱼ) × 100
contrib_var_corp <- matrix(NA, 2, 2)
for(j in 1:2) contrib_var_corp[,j] <- (E_corp[,j]^2 / lambda_corp[j]) * 100
rownames(contrib_var_corp) <- c("ventas","ganancias")
colnames(contrib_var_corp) <- c("Z1","Z2")
cat("\n=== CONTRIBUCIONES VARIABLES (%) ===\n")
print(round(contrib_var_corp, 2))

# --- 3.7 Contribuciones de individuos (%) ---
# contrib_ind_ij = (score_ij² / (n * λⱼ)) × 100
n <- nrow(datos_std)
contrib_ind_corp <- matrix(NA, n, 2)
for(j in 1:2) contrib_ind_corp[,j] <- (scores_corp[,j]^2 / (n * lambda_corp[j])) * 100
rownames(contrib_ind_corp) <- empresas
colnames(contrib_ind_corp) <- c("Z1","Z2")
cat("\n=== CONTRIBUCIONES INDIVIDUOS (%) ===\n")
print(round(contrib_ind_corp, 2))

# --- 3.8 Cosenos cuadrados (cos²) de VARIABLES ---
# cos²_var_ij = ρ(Xi, Zj)²  = loadings_ij²
cos2_var_corp <- loadings_corp^2
cat("\n=== COS² VARIABLES ===\n")
print(round(cos2_var_corp, 4))
# Si cos²_Z1 + cos²_Z2 = 1  → variable perfectamente representada en plano 1-2

# --- 3.9 Cosenos cuadrados (cos²) de INDIVIDUOS ---
# cos²_ind_ij = score_ij² / dist²_i(origen)
# dist² = suma de scores² sobre TODAS las componentes
dist2_ind <- rowSums(scores_corp^2)
cos2_ind_corp <- scores_corp^2 / dist2_ind
cat("\n=== COS² INDIVIDUOS ===\n")
print(round(cos2_ind_corp, 4))
# Valores cercanos a 1 → bien representados en ese eje
# Suma por fila = 1 (si usamos todos los ejes)


# =============================================================================
# BLOQUE 4: REGLAS PARA ELEGIR Nº DE COMPONENTES
# =============================================================================
cat("\n\n=== CRITERIOS PARA ELEGIR Nº DE COMPONENTES ===\n")
# 1) KAISER: retener componentes con λ > 1  (solo desde R)
cat("Criterio Kaiser (λ > 1):\n")
print(lambda_corp > 1)

# 2) CODO (Scree plot): buscar el 'codo' en el gráfico de valores propios
# 3) VARIANZA ACUMULADA: retener hasta explicar ≥ 70-80%
cat("Varianza acumulada:\n")
print(round(cumsum(lambda_corp) / sum(lambda_corp) * 100, 2))

# En FactoMineR se puede usar:
# fviz_eig(res.pca, addlabels=TRUE)  → ver el codo
# res.pca$eig                         → tabla completa


# =============================================================================
# BLOQUE 5: ACP CON FactoMineR (Flujo completo)
# =============================================================================

# Datos de ejemplo (usar los tuyos en el examen)
set.seed(42)
datos_ej <- read_sav("https://github.com/jgbabativam/Curso_Multivariado/raw/refs/heads/main/Datos/Calidad%20Whisky.sav")
#names(datos_ej) <- c("V1","V2","V3","V4","V5")

# --- 5.1 Ejecutar PCA ---
res.pca <- PCA(datos_ej,
               scale.unit = TRUE,   # TRUE = desde R  |  FALSE = desde Σ
               ncp = 5,             # número de componentes a calcular
               graph = FALSE)

# --- 5.2 Tabla de varianza explicada ---
cat("\n=== VARIANZA EXPLICADA (FactoMineR) ===\n")
print(round(res.pca$eig, 4))
# Columnas: eigenvalue | % variance | % cumulative variance

# --- 5.3 Resultados de VARIABLES ---
cat("\n=== COORDENADAS DE VARIABLES (correlaciones var-comp) ===\n")
print(round(res.pca$var$coord, 4))    # = loadings = ρ(Xi, Zj)

cat("\n=== CONTRIBUCIONES DE VARIABLES (%) ===\n")
print(round(res.pca$var$contrib, 4))  # suma por columna = 100

cat("\n=== COS² DE VARIABLES ===\n")
print(round(res.pca$var$cos2, 4))     # calidad de representación

# --- 5.4 Resultados de INDIVIDUOS ---
cat("\n=== COORDENADAS DE INDIVIDUOS (scores) ===\n")
print(round(head(res.pca$ind$coord, 5), 4))

cat("\n=== CONTRIBUCIONES DE INDIVIDUOS (%) ===\n")
print(round(head(res.pca$ind$contrib, 5), 4))

cat("\n=== COS² DE INDIVIDUOS ===\n")
print(round(head(res.pca$ind$cos2, 5), 4))

# --- 5.5 Gráficos principales ---

# Scree plot (criterio del codo + Kaiser)
fviz_eig(res.pca, addlabels = TRUE, ylim = c(0, 60))

# Plano de variables (círculo de correlaciones)
fviz_pca_var(res.pca,
             col.var = "contrib",           # colorear por contribución
             gradient.cols = c("blue","yellow","red"),
             repel = TRUE)

# Plano de individuos – colorear por cos2
fviz_pca_ind(res.pca,
             col.ind = "cos2",
             gradient.cols = c("blue","yellow","red"),
             repel = TRUE)

# Plano de individuos – colorear por contrib
fviz_pca_ind(res.pca,
             col.ind = "contrib",
             gradient.cols = c("blue","yellow","red"),
             repel = TRUE)

# Biplot (variables + individuos juntos)
fviz_pca_biplot(res.pca,
                col.var = "blue",
                col.ind = "gray",
                repel = TRUE)


# =============================================================================
# BLOQUE 6: VARIABLES E INDIVIDUOS SUPLEMENTARIOS (Ejercicio 8)
# =============================================================================

# Variables cuantitativas suplementarias: se proyectan en el plano pero
# NO participan en la construcción de los ejes. Sirven para validar/interpretar.

# En PCA():
#   quanti.sup = índices de columnas suplementarias cuantitativas
#   quali.sup  = índices de columnas suplementarias cualitativas
#   ind.sup    = índices de FILAS suplementarias (individuos)

# Ejemplo con datos reales del lab:
# res.pca <- PCA(datos_pca,
#                quanti.sup = c(8, 9),   # IPM y % pobres como suplementarias
#                ind.sup    = which(rownames(datos_pca) == "BOGOTA"),
#                scale.unit = TRUE,
#                graph      = FALSE)

# Acceder a coordenadas suplementarias:
# res.pca$quanti.sup$coord   → proyección de vars. suplementarias
# res.pca$ind.sup$coord      → coordenadas de individuo suplementario

# INTERPRETACIÓN:
# - Si una var. suplementaria queda paralela a un eje → ese eje "capta" esa var.
# - Si un individuo suplementario queda en el centro → no se diferencia del promedio.
# - Bogotá en el extremo negativo del eje 1 → bajos niveles de privación.


# =============================================================================
# BLOQUE 7: IDENTIFICAR VARIABLES/INDIVIDUOS CLAVE
# =============================================================================

# --- Variables PEOR representadas en Dimensión 1 ---
# Usar MENOR valor absoluto de coord[,1]  (NO de contrib)
coord_dim1 <- abs(res.pca$var$coord[, 1])
cat("\n=== PEOR REPRESENTADAS EN DIM 1 (menor |coord|) ===\n")
print(sort(coord_dim1)[1:2])

# --- Variables con PEOR contribución a Dimensión 2 ---
contrib_dim2 <- res.pca$var$contrib[, 2]
cat("\n=== PEOR CONTRIBUCIÓN A DIM 2 ===\n")
print(sort(contrib_dim2)[1:2])

# --- Individuos MEJOR representados (mayor cos2 en plano 1-2) ---
cos2_plano <- rowSums(res.pca$ind$cos2[, 1:2])
cat("\n=== INDIVIDUOS MEJOR REPRESENTADOS EN PLANO 1-2 ===\n")
print(sort(cos2_plano, decreasing = TRUE)[1:4])

# --- Individuos PEOR representados (menor cos2) ---
cat("\n=== INDIVIDUOS PEOR REPRESENTADOS ===\n")
print(sort(cos2_plano)[1:4])

# --- Departamento en EXTREMO DERECHO del eje 1 ---
coord_ind_dim1 <- res.pca$ind$coord[, 1]
dep_derecha <- names(which.max(coord_ind_dim1))
dep_izquierda <- names(which.min(coord_ind_dim1))
cat("\nExtremidad derecha Dim1:", dep_derecha)
cat("\nExtremidad izquierda Dim1:", dep_izquierda, "\n")

# Variables que lo caracterizan → las de mayor carga positiva en Dim1
cat("Variables positivas Dim1:\n")
print(sort(res.pca$var$coord[,1], decreasing = TRUE))

# --- Perfiles SIMILARES → menor distancia euclidiana entre scores ---
scores <- res.pca$ind$coord[, 1:2]
dist_matrix <- as.matrix(dist(scores))
diag(dist_matrix) <- Inf   # ignorar diagonal
idx <- which(dist_matrix == min(dist_matrix), arr.ind = TRUE)
cat("\nPar más SIMILAR:\n"); print(rownames(dist_matrix)[idx[1,]])

# --- Perfiles OPUESTOS → mayor distancia ---
diag(dist_matrix) <- 0
idx2 <- which(dist_matrix == max(dist_matrix), arr.ind = TRUE)
cat("Par más OPUESTO:\n"); print(rownames(dist_matrix)[idx2[1,]])


# =============================================================================
# BLOQUE 8: RESUMEN DE FÓRMULAS CLAVE
# =============================================================================
cat("
╔══════════════════════════════════════════════════════════════╗
║                   FÓRMULAS CLAVE ACP                        ║
╠══════════════════════════════════════════════════════════════╣
║ Componentes:   Z = X_std %*% E  (scores)                    ║
║ % varianza:    λⱼ / Σλ × 100                                 ║
║ Correlación:   ρ(Xᵢ,Zⱼ) = eᵢⱼ × √λⱼ  (solo desde R)       ║
║ Contrib. var:  (eᵢⱼ² / λⱼ) × 100  → suma col = 100          ║
║ Contrib. ind:  (scoreᵢⱼ² / (n·λⱼ)) × 100 → suma col = 100  ║
║ cos² var:      ρ(Xᵢ,Zⱼ)²  → calidad representación var      ║
║ cos² ind:      scoreᵢⱼ² / Σⱼ scoreᵢⱼ² → calidad ind         ║
╠══════════════════════════════════════════════════════════════╣
║ scale.unit=TRUE  → desde R → todas las vars. con igual peso  ║
║ scale.unit=FALSE → desde Σ → var. con mayor escala domina    ║
╠══════════════════════════════════════════════════════════════╣
║ CRITERIOS Nº COMPONENTES:                                    ║
║   Kaiser:  λ > 1  (solo desde R)                            ║
║   Codo:    quiebre en scree plot                             ║
║   % acum:  ≥ 70-80%                                         ║
╠══════════════════════════════════════════════════════════════╣
║ INTERPRETACIÓN EJES:                                        ║
║   Dim alta contrib positiva → eje de 'privación/problema'    ║
║   Ind con score alto en Dim1 → alto en esas privaciones      ║
║   Ind supl en centro → perfil promedio                       ║
╚══════════════════════════════════════════════════════════════╝
")
