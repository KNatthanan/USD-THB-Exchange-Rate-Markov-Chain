P_matrix <- matrix(c(
  0.982, 0.018, 0.000, 0.000, 0.000,
  0.000, 0.967, 0.033, 0.000, 0.000,
  0.000, 0.021, 0.951, 0.028, 0.000,
  0.000, 0.000, 0.044, 0.941, 0.015,
  0.000, 0.000, 0.000, 0.119, 0.881
), nrow = 5, byrow = TRUE)

#ความน่าจะเป็นในขั้นที่ i
calc_f_ij <- function(P, n) {
  f <- P
  if (n > 1) {
    for (step in 2:n) {
      diag(f) <- 0
      f <- P %*% f
    }
  }
  return(f)
}
f_5 <- calc_f_ij(P_matrix, n = 5)
print("เมทริกซ์ f_ij^(5):")
print(round(f_5, 4))

#กราฟ
library(DiagrammeR)
grViz("
digraph markov {

graph [
  layout = dot,
  rankdir = LR,
  bgcolor = white,
  nodesep = 0.8,
  ranksep = 1.2,
  pad = 0.3
]

node [
  shape = circle,
  style = filled,
  color = '#555555',
  penwidth = 2,
  fontname = 'Arial',
  fontsize = 18,
  width = 0.7,
  height = 0.7
]

edge [
  color = '#555555',
  penwidth = 1.5,
  arrowsize = 0.7,
  fontname = 'Arial',
  fontsize = 12,
  fontcolor = '#333333'
]

1 [label = '1', fillcolor = '#F8BBD0']
2 [label = '2', fillcolor = '#BBDEFB']
3 [label = '3', fillcolor = '#C8E6C9']
4 [label = '4', fillcolor = '#FFF9C4']
5 [label = '5', fillcolor = '#D1C4E9']

1 -> 1 [label = '0.982']
1 -> 2 [label = '0.018']

2 -> 2 [label = '0.967']
2 -> 3 [label = '0.033']

3 -> 2 [label = '0.021']
3 -> 3 [label = '0.951']
3 -> 4 [label = '0.028']

4 -> 3 [label = '0.044']
4 -> 4 [label = '0.941']
4 -> 5 [label = '0.015']

5 -> 4 [label = '0.119']
5 -> 5 [label = '0.881']
}
")

#Steady-State Distribution
A <- t(P) - diag(5)
A[5, ] <- 1
b <- c(0, 0, 0, 0, 1)
pi <- solve(A, b)
print(round(pi, 4))

#ค่าคาดหมาย
rownames(P) <- colnames(P) <- paste0("State_", 1:5)

cat("--- Step 1: Transition Matrix P ---\n")
print(P)
cat("\n")
P_sub <- P[-3, -3]

cat("--- Step 2: P_sub (State 3 removed) ---\n")
print(P_sub)
cat("\n")
I <- diag(4)       
I_minus_Psub <- I - P_sub
rownames(I_minus_Psub) <- colnames(I_minus_Psub) <- rownames(P_sub)
cat("--- Step 3: I - P_sub ---\n")
print(I_minus_Psub)
cat("\n")
ones <- rep(1, 4)  
mfpt_to_3 <- solve(I_minus_Psub, ones)
cat("--- Step 4: Mean First Passage Time (MFPT) to State 3 ---\n")
mfpt_df <- data.frame(
  From = rownames(P_sub),
  To = rep("State_3", 4),
  Expected_Steps = round(mfpt_to_3, 4)
)
print(mfpt_df, row.names = FALSE)
cat("\n")
p_3_to_others <- P[3, -3]
mrt_3 <- 1 + sum(p_3_to_others * mfpt_to_3)
cat("--- Step 5: Mean Return Time (MRT) for State 3 ---\n")
cat("Probabilities from State 3 to others:\n")
print(p_3_to_others)
cat("\nMRT =", round(mrt_3, 4), "steps\n")

#การผ่านมาเป็นครั้งแรก
f <- P
for (step in 2:5) { diag(f) <- 0; f <- P %*% f }
round(f, 4)