to_su2 <- function(u) {
  # Acceder a la matriz de la compuerta a través del slot 'data'
  u_matrix <- u$data
  
  # Calcular el determinante de la matriz 2x2 manualmente.
  det_u <- u_matrix[1, 1] * u_matrix[2, 2] - u_matrix[1, 2] * u_matrix[2, 1]
  
  # Si el determinante es cero, la matriz no es unitaria
  if (det_u == 0) {
    stop("La compuerta no es unitaria y no puede ser ajustada a SU(2).")
  }
  
  # Calcular el factor de ajuste
  # Se usa as.complex() para manejar correctamente los números complejos y evitar NaNs
  factor_ajuste <- sqrt(as.complex(1 / det_u))
  
  # Multiplicar la matriz original por el factor de ajuste
  u$data <- u$data * factor_ajuste
  
  # Retornar la compuerta ajustada
  return(u)
}

trace_dist <- function(u, v) {
  
  # Calcular la diferencia entre las matrices de los objetos 'Operator'
  diff_op <- u - v
  
  # Utilizar la función 'adjoint' para obtener el conjugado traspuesto
  adj_diff_op <- adjoint(diff_op)
  
  # Multiplicar la adjunta por la matriz de diferencia.
  product_matrix <- adj_diff_op[[diff_op]]
  
  # Calcular la raíz cuadrada de la matriz del producto
  
  eig <- eigen(product_matrix$data)  # complex eigen-decomposition
  V <- eig$vectors
  D <- diag(sqrt(eig$values))  # sqrt of eigenvalues
  sqrt_matrix <- V %*% D %*% solve(V)
  
  # Calcular la traza de la matriz resultante (suma de los elementos de la diagonal)
  trace_value <- sum(diag(sqrt_matrix))
  
  # El resultado final es 0.5 por el valor real de la traza
  result <- 0.5 * Re(trace_value)
  
  return(result)
}

# create_unitaries <- function(base, limit) {
#   # Inicializar la lista que almacenará las compuertas creadas
#   gate_list <- list()
#   
#   # Incluir la compuerta identidad (de longitud 0) como caso base
#   gate_list <- append(gate_list, Identity())
#   
#   bitprodsk <- function(nbits) {
#     if (nbits == 0) {
#       return(list(c()))  # lista con vector vacío, no integer(0)
#     }
#     grids <- replicate(nbits, c(0, 1), simplify = FALSE)
#     combos <- expand.grid(grids)
#     apply(combos, 1, as.integer, simplify = FALSE)  # lista de vectores
#   }
#   
#   # Iterar sobre la longitud de las combinaciones de bits
#   # El 'limit' define la longitud máxima de las secuencias de compuertas
#   for (width in 1:limit) {
#     # Generar todas las combinaciones binarias de la longitud actual
#     bits_combinations <- bitprodsk(width)
#     
#     # Iterar sobre cada combinación de bits
#     for (i in 1:nrow(bits_combinations)) {
#       bits <- bits_combinations[i, ]
#       
#       # Iniciar la compuerta compuesta con la compuerta identidad
#       u_current <- Identity()
#       
#       # Iterar sobre cada bit en la combinación para multiplicar las compuertas base
#       for (bit in bits) {
#         # Acceder a la compuerta base correspondiente (índice 1 para el bit 0, índice 2 para el bit 1)
#         base_gate <- base[[bit + 1]]
#         
#         # Multiplicar la compuerta actual con la compuerta base
#         # Se usa la función de multiplicación de matrices ('%*%') en el slot 'data'
#         u_current$data <- u_current$data %*% base_gate$data
#       }
#       
#       # Añadir la compuerta compuesta a la lista
#       gate_list <- append(gate_list, u_current)
#     }
#   }
#   
#   return(gate_list)
# }
create_unitaries <- function(base, limit) {
  gate_list <- list()
  
  bitprodsk <- function(nbits) {
    if (nbits == 0) {
      return(list(c()))  # lista con vector vacío, no integer(0)
    }
    grids <- replicate(nbits, c(0, 1), simplify = FALSE)
    combos <- expand.grid(grids)
    apply(combos, 1, as.integer, simplify = FALSE)  # lista de vectores
  }
  
  for (width in 0:(limit-1)) {
    for (bits in bitprodsk(width)) {
      u <- Identity()  # identidad inicial
      if (length(bits) > 0) {
        for (bit in bits) {
          u <- Operator(u$data %*% base[[bit+1]]$data)
        }
      }
      gate_list <- append(gate_list, list(u$data))
    }
  }
  
  return(gate_list)
}

# find_closest_u <- function(gate_list, u) {
#   # Inicializar la distancia mínima a un valor muy alto (infinito).
#   min_dist <- Inf
#   
#   # Inicializar la compuerta más cercana como la compuerta de identidad,
#   # que sirve como un valor predeterminado.
#   min_u <- Identity()
#   
#   # Iterar sobre cada compuerta en la lista pre-computada.
#   for (gate in gate_list) {
#     # Calcular la distancia de traza entre la compuerta actual de la lista y la compuerta teórica 'u'.
#     tr_dist <- trace_dist(gate, u)
#     
#     # Comprobar si esta distancia es menor que la distancia mínima encontrada hasta ahora.
#     if (tr_dist < min_dist) {
#       # Si es así, actualizar la distancia mínima y guardar la compuerta actual como la más cercana.
#       min_dist <- tr_dist
#       min_u <- gate
#     }
#   }
#   
#   # Devolver la compuerta que se encontró como la más cercana.
#   return(min_u)
# }
find_closest_u <- function(gate_list, u) {
  # Inicializar la distancia mínima a un valor muy alto (infinito).
  min_dist <- 10
  
  # Inicializar la compuerta más cercana como la compuerta de identidad,
  # que sirve como un valor predeterminado.
  min_u <- Identity()
  
  # Iterar sobre la lista de compuertas usando un índice numérico.
  for (i in 1:length(gate_list)) {
    # Acceder a cada objeto completo de la lista
    gate <- Operator(gate_list[[i]])
    
    # Calcular la distancia de traza entre la compuerta actual de la lista y la compuerta teórica 'u'.
    tr_dist <- trace_dist(gate, u)
    
    # Comprobar si esta distancia es menor que la distancia mínima encontrada hasta ahora.
    if (tr_dist < min_dist) {
      # Si es así, actualizar la distancia mínima y guardar la compuerta actual como la más cercana.
      min_dist <- tr_dist
      min_u <- gate
    }
  }
  
  # Devolver la compuerta que se encontró como la más cercana.
  return(min_u)
}

u_to_bloch <- function(u) {
  # Acceder a los elementos de la matriz de la compuerta a través del slot 'data'
  u_matrix <- u$data
  a <- u_matrix[1, 1]
  b <- u_matrix[1, 2]
  c <- u_matrix[2, 1]
  d <- u_matrix[2, 2]
  
  # Calcular el ángulo de rotación (theta)
  # La fórmula se deriva de la traza de la matriz y el coseno del ángulo
  angle_rad <- Re(acos((a + d) / 2))
  
  # Calcular el seno del ángulo para evitar divisiones por cero
  sin_angle <- sin(angle_rad)
  
  # Manejar el caso especial donde el seno es casi cero,
  # lo que indica una rotación trivial.
  if (sin_angle < 1e-10) {
    # En este caso, el eje se define convencionalmente como el eje Z
    axis <- c(0, 0, 1)
  } else {
    # Calcular las componentes del vector del eje de rotación (n)
    # Las fórmulas provienen de la expansión de la matriz unitaria
    # Se utiliza la función 'Re' para obtener la parte real de los resultados
    nx <- Re((b + c) / (2i * sin_angle))
    ny <- Re((b - c) / (2 * sin_angle))
    nz <- Re((a - d) / (2i * sin_angle))
    
    # Normalizar el vector del eje
    #norm <- sqrt(nx^2 + ny^2 + nz^2)
    axis <- c(nx, ny, nz) #/ norm
  }
  
  # Devolver una lista que contiene el vector del eje y el ángulo total de la rotación
  # El ángulo total es el doble del ángulo calculado
  return(list(axis = axis, angle = 2 * angle_rad))
}

gc_decomp <- function(u) {
  
  # Función auxiliar para diagonalizar una matriz.
  # La diagonalización nos permite cambiar la base de un operador.
  diagonalize <- function(mat) {
    # Usamos eigen() para obtener los autovalores y autovectores.
    # Los autovectores 'v' forman la matriz de transformación.
    eig_result <- eigen(mat)
    return(Operator(eig_result$vectors))
  }
  
  # Obtener el eje de rotación y el ángulo de la compuerta 'u' en la esfera de Bloch.
  bloch_params <- u_to_bloch(u)
  axis <- bloch_params$axis
  theta <- bloch_params$angle
  
  # Calcular el ángulo 'phi' usando la fórmula del conmutador de grupo.
  # Esta fórmula balancea las compuertas para que se puedan aproximar mejor.
  phi <- 2.0 * asin(sqrt(sqrt(0.5 - 0.5 * cos(theta / 2))))
  
  # Construir las compuertas 'v' y 'w', que son rotaciones simples en los ejes X e Y.
  v <- RotationX(phi)
  if (axis[3] > 0) {
    w <- RotationY(2 * pi - phi)
  } else {
    w <- RotationY(phi)
  }
  
  # Diagonalizar las matrices para encontrar las transformaciones de base.
  ud <- Operator(diagonalize(u$data))
  # Este es el conmutador de grupo, pero sin la transformación de base.
  vw_product <- v[[w[[adjoint(v)[[adjoint(w)]]]]]]
  vwvdwd <- Operator(diagonalize(vw_product$data))
  
  # Encontrar la matriz de transformación 's' que alinea el conmutador con la compuerta original.
  s <- Operator(ud[[adjoint(vwvdwd)]])
  
  # Transformar 'v' y 'w' con 's' para que actúen en la base correcta.
  v_hat <- Operator(s[[v[[adjoint(s)]]]])
  w_hat <- Operator(s[[w[[adjoint(s)]]]])
  
  # Devolver las compuertas 'v_hat' y 'w_hat'
  return(list(v_hat = v_hat, w_hat = w_hat))
}

sk_algo <- function(u, gates, n) {
  # Caso base de la recursión: si n es 0, buscamos la compuerta más cercana en la lista.
  if (n == 0) {
    return(find_closest_u(gates, u))
  } else {
    # Paso recursivo:
    # 1. Obtener una primera aproximación con la recursión en n-1.
    u_next <- sk_algo(u, gates, n - 1)
    
    # 2. Calcular la diferencia entre la compuerta ideal y la aproximación
    #    utilizando la multiplicación de matrices.
    #    (u @ u_next.adjoint()) en R se convierte a:
    diff_op <- u[[adjoint(u_next)]]
    
    # 3. Descomponer esta diferencia en dos compuertas más simples (v y w)
    #    utilizando la descomposición del conmutador de grupo.
    decomposed_ops <- gc_decomp(diff_op)
    v <- decomposed_ops$v_hat
    w <- decomposed_ops$w_hat
    
    # 4. Obtener las aproximaciones mejoradas de v y w.
    v_next <- sk_algo(v, gates, n - 1)
    w_next <- sk_algo(w, gates, n - 1)
    
    # 5. Combinar los resultados para obtener una aproximación aún mejor.
    # La fórmula es: v_next@w_next@v_next.adjoint()@w_next.adjoint()@u_next
    result_matrix <- 
      v_next[[w_next[[adjoint(v_next)[[adjoint(w_next)[[u_next]]]]]]]]
    
    # 6. Devolver el resultado como un nuevo objeto Operator.
    return(Operator(result_matrix))
  }
}

random_gates <- function(min_length, max_length, num_experiments) {
  # 1. Preparar las compuertas base (Hadamard y T-gate) ajustadas a SU(2).
  base <- list(to_su2(Hadamard()), to_su2(Tgate()))
  
  # 2. Generar una compuerta objetivo aleatoria.
  #    Utiliza RotacionesX, Y, Z para crear una compuerta SU(2) aleatoria.
  #    Se usa un número aleatorio entre 0 y 2*pi para cada rotación.
  u <- Operator(RotationX(2.0 * pi * runif(1))$data %*% 
                  RotationY(2.0 * pi * runif(1))$data %*% 
                  RotationZ(2.0 * pi * runif(1))$data)
  
  # 3. Inicializar variables para encontrar la mejor aproximación.
  min_dist <- 1000
  min_u <- Identity()
  
  # 4. Bucle principal para los experimentos.
  for (i in 1:num_experiments) {
    # Generar una longitud de secuencia aleatoria.
    seq_length <- min_length + sample(0:max_length, 1)
    u_approx <- Identity()
    
    # 5. Construir una compuerta de aproximación aleatoria.
    for (j in 1:seq_length) {
      g <- sample(1:2, 1) # Selecciona una compuerta base aleatoria (1 o 2)
      u_approx <- u_approx[[base[[g]]]]
    }
    
    # 6. Calcular la distancia de traza.
    dist <- trace_dist(u, u_approx)
    
    # 7. Actualizar la mejor aproximación si la distancia es menor.
    if (dist < min_dist) {
      min_dist <- dist
      min_u <- u_approx
    }
  }
  
  # 8. Calcular el producto escalar de los estados resultantes.
  #    Esto mide la fidelidad de la aproximación en un estado inicial.
  #    La función 'oapply' aplica un operador a un estado.
  phi1 <- Operator(u)[[zeros(1)]]
  phi2 <- Operator(min_u)[[zeros(1)]]
  #phi1 <- oapply(u, zeros(1))
  #phi2 <- oapply(min_u, zeros(1))
  
  # El producto punto se calcula con la suma de los productos conjugados.
  dot_product <- sum(Conj(phi1$data) * phi2$data)
  
  # 9. Imprimir los resultados.
  cat(sprintf("Trace distance: %.4f, States dot product: %.4f\n", 
              min_dist, abs(dot_product)))
  
  # Devolver los resultados si es necesario.
  #return(list(min_dist = min_dist, min_u = min_u))
}

main_qvirus <- function() {
  # --- Configuración inicial ---
  num_experiments <- 10
  depth <- 8
  recursion <- 4
  
  cat(sprintf("SK algorithm - depth: %d, recursion: %d, experiments: %d\n", 
              depth, recursion, num_experiments))
  
  # --- Algoritmo de Solovay-Kitaev ---
  # 1. Preparar las compuertas base (H y T) ajustadas a SU(2).
  base <- list(to_su2(Hadamard()), to_su2(Tgate()))
  
  # 2. Pre-computar la biblioteca de compuertas.
  gates <- create_unitaries(base, depth)
  
  sum_dist <- 0.0
  
  for (i in 1:num_experiments) {
    # 3. Generar una compuerta objetivo aleatoria.
    u <- RotationX(2.0 * pi * runif(1))[[
      RotationY(2.0 * pi * runif(1))[[
        RotationZ(2.0 * pi * runif(1))]]]]
    
    # 4. Encontrar una aproximación usando el algoritmo SK.
    u_approx <- sk_algo(u, gates, recursion)
    
    # 5. Calcular la distancia de traza y la fidelidad del estado.
    dist <- trace_dist(u, u_approx)
    sum_dist <- sum_dist + dist
    
    # Aplicar las compuertas a un estado de inicio (cero).
    phi1 <- Operator(u)[[zeros(1)]]
    phi2 <- Operator(u)[[zeros(1)]]
    
    # Calcular el producto escalar (fidelidad).
    dot_product <- sum(Conj(phi1$data) * phi2$data)
    
    # 6. Imprimir los resultados del experimento.
    cat(sprintf("Trace distance: %.4f, States dot product: %.4f\n", 
                dist, Re(dot_product)))
  }
  
  # 7. Imprimir los resultados promedios.
  cat(sprintf("Gates: %d, Mean Trace Dist: %.4f\n", 
              length(gates), sum_dist / num_experiments))
  
  # --- Experimento aleatorio de comparación ---
  min_length <- 10
  max_delta <- 50
  max_tries <- 1000
  
  cat(sprintf("Random Experiment, seq length: %d - %d, tries: %d\n", 
              min_length, max_delta, max_tries))
  
  for (i in 1:num_experiments) {
    # 8. Ejecutar el experimento de búsqueda aleatoria.
    random_gates(min_length, max_delta, max_tries)
  }
}
