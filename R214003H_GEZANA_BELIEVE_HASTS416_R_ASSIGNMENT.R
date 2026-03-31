#A1
install.packages("igraph")
library(igraph)
library(markovchain)
P1 <- matrix(c(
  1.0, 0.0, 0.0, 0.0, 0.0,
  0.5, 0.0, 0.0, 0.0, 0.5,
  0.2, 0.0, 0.0, 0.0, 0.8,
  0.0, 0.0, 1.0, 0.0, 0.0,
  0.0, 0.0, 0.0, 1.0, 0.0
), nrow = 5, byrow = TRUE)
states1 <- c("S1", "S2", "S3", "S4", "S5")
rownames(P1) <- states1
colnames(P1) <- states1
mc1 <- new("markovchain",
           states = states1,
           transitionMatrix = P1,
           name = "MC_A1")
print(mc1)

#(a) Markhov Chain
plot(mc1,main = "A1: 5-State Markov Chain",
     layout = layout_in_circle,
     edge.arrow.size = 0.8,
     edge.label.cex = 1.2,
     vertex.color = "lightblue",
     vertex.size = 40,
     vertex.label.cex = 1.5,
     vertex.label.color = "black")
#The diagram shows S1 as an absorbing state (self-loop with 
#probability 1). S2 transitions to S1 (0.5) and S5 (0.5). 
#S3 transitions to S1 (0.2) and S5 (0.8). S4 transitions to S3 (1.0).
#S5 transitions to S4 (1.0). This creates a cycle S4 → S3 → S5 → S4 and S3 → S5 → S4 → S3.

communicatingClasses(mc1)
recurrentClasses(mc1)

transientClasses(mc1)

absorbingStates(mc1)
period(mc1)
#Recurrent classes: {S1} and {S3, S4, S5}.
#Transient class: {S2}-from S2 the chain may go to S1 or S5 and never return to S2.
#Absorbing state: S1 (once S1 is entered, the chain stays forever because S1 has self-loop with probability of 1).
#Reflecting states: None. A reflecting state would require P(i→i) = 0 with all probability returning from outside; that structure is not present here.
#Periods: S1 has period 1 (aperiodic, absorbing),
#S3, S4, S5 each have period 3 (the cycle S3→S5→S4→S3 has length 3). S2 is transient, period undefined.


#(b) trajectories of the chain
set.seed(123)
n_steps <- 30
library(ggplot2)
traj1 <- rmarkovchain(n = n_steps, object = mc1,
                      t0 = sample(states1, 1))
traj2 <- rmarkovchain(n = n_steps, object = mc1,
                      t0 = sample(states1, 1))
traj3 <- rmarkovchain(n = n_steps, object = mc1,
                      t0 = sample(states1, 1))

cat("Trajectory 1:", traj1, "\n")
cat("Trajectory 2:", traj2, "\n")
cat("Trajectory 3:", traj3, "\n")
state_num <- function(traj) as.numeric(factor(traj, levels = states1))

df_traj <- data.frame(Step = rep(1:n_steps, 3),
  State = c(state_num(traj1), state_num(traj2), state_num(traj3)),
  Trajectory = rep(c("Traj 1","Traj 2","Traj 3"), each = n_steps))

ggplot(df_traj, aes(x = Step, y = State, colour = Trajectory)) +
  geom_line() + geom_point(size = 1.5) +
  scale_y_continuous(breaks = 1:5, labels = states1) +
  labs(title = "A1(b): Three Simulated Trajectories",
       x = "Step", y = "State") +
  theme_bw()

#Trajectories starting directly in {S3, S4, S5} cycle S3→S5→S4→S3 indefinitely. Once in S1, the chain stays there permanently. This confirms: S1 is absorbing, and {S3, S4, S5} form a periodic recurrent class.

#(c) steady state probabilities
ss1 <- steadyStates(mc1)
print(ss1)

#R only produced steady states showing absorption into S1 only
#[2,]  0  0  1/3  1/3  1/3 is steady states for uniform over (S3,S4,S5) cycle

is.irreducible(mc1)
#There are two steady-state distributions, one per recurrent class. (1) If the chain ends up absorbed in S1, the long-run probability of being in S1 is 1. (2) Within the periodic recurrent class {S3, S4, S5}, the long-run time-average is 1/3 for each of S3, S4, S5, reflecting the uniform 3-cycle. S2 has long-run probability 0 since it is transient.

#Ergodicity: The chain is not ergodic. An ergodic chain must be irreducible and aperiodic. This chain has multiple communicating classes and contains periodic states (period 3), so neither condition holds.




#(d) Unconditional probabilities
library(reshape2)
pi0 <- rep(1/5, 5)
names(pi0) <- states1

n_time <- 50
probs <- matrix(NA, nrow = n_time + 1, ncol = 5)
probs[1, ] <- pi0

for (t in 1:n_time) {
  probs[t + 1, ] <- probs[t, ] %*% P1}

df_probs <- as.data.frame(probs)
colnames(df_probs) <- states1
df_probs$Time <- 0:n_time

df_long <- melt(df_probs, id.vars = "Time",
                variable.name = "State", value.name = "Probability")

ggplot(df_long, aes(x = Time, y = Probability, colour = State)) +
  geom_line(linewidth = 0.8) +
  labs(title = "A1(d): Unconditional State Probabilities Over Time",
       subtitle = "Uniform initial distribution",
       x = "Time Step n", y = "P(X_n = s)") +
  theme_bw()

#The probability of S2 drops to 0 immediately after step 1 (transient state drains instantly). S1 absorbs probability steadily over time as trajectories from S2 and eventually from the cycle {S3,S4,S5} are trapped. The probabilities of S3, S4, S5 remain close to each other but slowly decrease as absorption into S1 claims more probability mass. Full convergence is slow because the only route into S1 from the cycle is through S2, which the cycle itself cannot reach — so the long-run split depends on the initial distribution. The probabilities within {S3,S4,S5} oscillate with period 3 (visible as small ripples in the plot) before settling.


#A2
P2 <- matrix(c(
  0,   1,   0,   0,   0,   0,   0,
  1,   0,   0,   0,   0,   0,   0,
  0,   0,   0,   0.4, 0.2, 0.2, 0.2,
  0,   0,   0,   0,   0.2, 0.4, 0.4,
  0.3, 0,   0,   0.1, 0.3, 0.1, 0.2,
  0,   0,   0,   0.2, 0.2, 0.3, 0.3,
  0,   0,   0,   0.5, 0.2, 0.2, 0.1
), nrow = 7, byrow = TRUE)

states2 <- c("S1","S2","S3","S4","S5","S6","S7")
rownames(P2) <- states2
colnames(P2) <- states2

mc2 <- new("markovchain",
           states = states2,
           transitionMatrix = P2,
           name = "MC_A2")
print(mc2)
#(a) Markhov Chain
plot(mc2,main = "A2: Communicating Classes",
     layout = layout_in_circle,
     edge.arrow.size = 1,
     edge.label = NA,
     vertex.size = 45,
     vertex.label.cex = 1.4,
     vertex.color = c("lightblue","lightblue", 
                      "orange",                 
                      "lightgreen","lightgreen","lightgreen","lightgreen"),
     vertex.frame.color = "black")

#The diagram shows: a 2-cycle between S1 and S2 (S1↔S2). S3 connects only into {S4,S5,S6,S7} but not back to S3 (transient). S5 is the only state with a path back to S1/S2 (via P(S5→S1)=0.3). States S4,S5,S6,S7 form a densely connected subgraph with all positive probabilities among them.

#(b)Classes
communicatingClasses(mc2)
recurrentClasses(mc2)
transientClasses(mc2)
absorbingStates(mc2)
period(mc2)

#Recurrent classes: {S1, S2} and {S4, S5, S6, S7}.
#Transient class: {S3} - from S3 the chain moves to {S4,S5,S6,S7} and never returns to S3.
#Absorbing states: None. No state has a self-loop of probability 1.
#Reflecting states: None.
#Periods: S1 and S2 have period 2 (the 2-cycle S1→S2→S1). S4, S5, S6, S7 have period 1 (aperiodic - S5 has a self-loop P(S5→S5)=0.3, making GCD of return times = 1). S3 is transient (period is undefined).


#(c) trajectories
set.seed(123)
n_steps2 <- 40
traj2_1 <- rmarkovchain(n = n_steps2, object = mc2,
                        t0 = sample(states2, 1))
traj2_2 <- rmarkovchain(n = n_steps2, object = mc2,
                        t0 = sample(states2, 1))

cat("Trajectory 1 start:", traj2_1[1], "\n")
cat("Trajectory 1:", traj2_1, "\n\n")
cat("Trajectory 2 start:", traj2_2[1], "\n")
cat("Trajectory 2:", traj2_2, "\n")

state_num2 <- function(traj) as.numeric(factor(traj, levels = states2))

df2 <- data.frame(Step = rep(1:n_steps2, 2),
  State = c(state_num2(traj2_1), state_num2(traj2_2)),
  Trajectory = rep(c("Traj 1","Traj 2"), each = n_steps2))

ggplot(df2, aes(x = Step, y = State, colour = Trajectory)) +
  geom_line() + geom_point(size = 1.5) +
  scale_y_continuous(breaks = 1:7, labels = states2) +
  labs(title = "A2(c): Two Simulated Trajectories",
       x = "Step", y = "State") +
  theme_bw()

#Trajectory 1 starts in transient S3, quickly moves into {S4,S5,S6,S7}, then exits via S5→S1 (P=0.3) and becomes trapped in the period-2 cycle S1↔S2. Once in the {S1,S2} cycle, the state alternates strictly between S1 and S2. Trajectory 2 starts in S5, never hits S1, and wanders within the aperiodic class {S4,S5,S6,S7}. This shows that the long-run behaviour depends critically on which recurrent class is reached.

#(d) limiting probabilities
ss2 <- steadyStates(mc2)
print(round(ss2, 4))
is.irreducible(mc2)
#Calculation for {S1,S2}: Solve π·P = π with π1+π2=1. The 2-cycle gives π1 = π2 = 0.5.
#Calculation for {S4,S5,S6,S7}: Solve the 4×4 linear system. The unique stationary distribution is approximately π4≈0.238, π5≈0.262, π6≈0.262, π7≈0.238.
#Ergodicity: The chain is NOT ergodic. It is not irreducible (multiple communicating classes). Furthermore, the {S1,S2} class is periodic (period 2). An ergodic chain requires irreducibility and aperiodicity, so both conditions fail here


#A3
states3 <- c("Light", "Heavy", "Jammed")
# Transition matrix 1 PM to 4 PM
P3_A <- matrix(c(
  0.4, 0.4, 0.2,
  0.3, 0.4, 0.3,   
  0.0, 0.1, 0.9 
), nrow = 3, byrow = TRUE)
P3_A <- P3_A / rowSums(P3_A)

# Transition matrix 4 PM to 6 PM
P3_B <- matrix(c(
  0.1, 0.5, 0.4,
  0.1, 0.3, 0.6,
  0.0, 0.1, 0.9
), nrow = 3, byrow = TRUE)
P3_B <- P3_B / rowSums(P3_B)

rownames(P3_A) <- states3; colnames(P3_A) <- states3
rownames(P3_B) <- states3; colnames(P3_B) <- states3

cat("P_A (1PM–4PM) normalised:\n"); print(round(P3_A, 4))
cat("\nP_B (4PM–6PM) normalised:\n"); print(round(P3_B, 4))

# Initial state: Light at 1PM → π0 = (1, 0, 0)
pi0_3 <- c(1, 0, 0)
names(pi0_3) <- states3

# Matrix exponentiation: P^n = repeated multiplication
# P_A^9
mat_pow <- function(M, n) {result <- diag(nrow(M))
  for (i in seq_len(n)) result <- result %*% M
  result}

PA9  <- mat_pow(P3_A, 9)
PB6  <- mat_pow(P3_B, 6)

# Distribution at 4 PM
pi_4PM <- pi0_3 %*% PA9
cat("Distribution at 4PM:\n")
print(round(pi_4PM, 4))

# Distribution at 6 PM
pi_6PM <- pi_4PM %*% PB6
cat("\nDistribution at 6PM:\n")
print(round(pi_6PM, 4))
#Starting from Light traffic at 1 PM, by 6 PM there is approximately a 1.5% chance of Light traffic, a 13.0% chance of Heavy traffic, and a 85.3% chance of Jammed traffic. This makes intuitive sense: rush hour (4PM–6PM) is characterised by high absorption into Jammed state (P(Jammed→Jammed)=0.85), and once jammed, the road rarely clears. The afternoon peak (4PM–6PM) matrix strongly drives the chain toward Jammed.


#(b) 10,000 trajectories
set.seed(2024)
N_sim   <- 10000
n_steps_A <- 9   
n_steps_B <- 6  

sim_traj <- function(pi_A, pi_B, n_A, n_B, init_state) {
  state <- init_state
  for (i in 1:n_A) {state <- sample(states3, 1, prob = pi_A[state, ])}
  for (j in 1:n_B) {state <- sample(states3, 1, prob = pi_B[state, ])}
  return(state)}
final_states <- replicate(N_sim, sim_traj(P3_A, P3_B,
                                          n_steps_A, n_steps_B,
                                          "Light"))
freq_table <- table(final_states) / N_sim
cat("\nSimulated distribution at 6PM (N=10,000):\n")
print(round(freq_table, 4))
# Comparison with analytical
analytical <- c(Light = pi_6PM[1,"Light"],
                Heavy = pi_6PM[1,"Heavy"],
                Jammed = pi_6PM[1,"Jammed"])

simulated <- c(Light  = as.numeric(freq_table["Light"]),
  Heavy  = as.numeric(freq_table["Heavy"]),
  Jammed = as.numeric(freq_table["Jammed"]))

cat("\n# Comparison with analytical:\n")
comp_table <- rbind(Analytical  = round(analytical, 4),
                    `Monte-Carlo` = round(simulated, 4))
print(comp_table)

cat("\n# Max absolute difference:", round(max(abs(analytical - simulated)), 4), "\n")
library(ggplot2)
comp_df <- data.frame(State  = rep(states3, 2),
  Prob   = c(analytical, simulated),
  Method = rep(c("Analytical", "Monte-Carlo"), each = 3))

ggplot(comp_df, aes(x = State, y = Prob, fill = Method)) +
  geom_bar(stat = "identity", position = "dodge") +
  labs(title = "A3(b): Analytical vs Monte-Carlo at 6PM",
       y = "Probability", x = "Traffic State") +
  scale_fill_manual(values = c("Analytical" = "steelblue", "Monte-Carlo" = "darkorange")) +
  theme_bw()
#The Monte-Carlo estimates (Light≈1.48%, Heavy≈13.26%, Jammed≈85.26%) are very close to the analytical values (Light≈1.33%, Heavy≈13.25%, Jammed≈85.42%). The small differences are attributable to Monte-Carlo sampling error, which decreases as √(1/N) ≈ 1% for N=10,000 simulations. The simulation successfully verifies the analytical calculation. Both approaches confirm that at 6 PM there is over 85% probability that traffic is in the Jammed state, reflecting rush-hour dynamics captured by the time-inhomogeneous transition matrices.