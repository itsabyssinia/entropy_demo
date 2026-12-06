# entropy_demo
A Python demo for the statistical mechanics definition of entropy and the second law of thermodynamics

This demo uses coin tosses to explain the statistical basis of entropy and the second law. The exact coin lineup is a microstate. The number of heads is a macrostate. With 4 fair coins, 6 lineups give 2 heads and only 1 gives all heads. The demo compares simulated counts with these theoretical probabilities. 

The gas model uses the same idea. Each particle can be on either side of the original divider. After release, a particles chance of being on the left equals the left fraction of the box, so a 25% starting compartment holds about 5 out of 20 particles on average. Each draw is an independet equilibrium snapshot. The model illustrates the probabilities of different arrangements and leaves out the motion and timing of expansion.

Parameters you can change
- Number of coins or gas particles — Change the size of the system in each trial.
- Number of trials — See how the observed results compare with the predicted probabilities as you collect more samples.
- Gas divider position — Start the gas in 25%, 50%, or 75% of the box. This changes the amount of expansion, the entropy increase, and the expected fraction of particles on the left.
- Gas probability band — Adjust how wide a range around the expected fraction you want to include when comparing observed and predicted results.
- Expected counts — Choose whether to display the theoretical counts alongside the simulated results.
- Random seed — Repeat the same simulated run with the same settings.

Setup
Save the script as main.py 

Commands
Toss 4 coins: **python3 main.py --coins 4** 
Compare 100 coin tosses with the prediction: **python3 main.py --coins 4 --trials 100 --expected**
Open the gas box: **python3 main.py --particles 20**
List every option: **python3 main.py --help**

Press Enter to toss or advance the gas demo. The first Enter in the gas demo removes the divider. Type q to quit either manual mode.

Math and validation
- For N coins or particles and k heads or left-side particles, there are g = C(N,k) patterns. Their combined probability is P(k) = g × p^k × (1-p)^(N-k), where p is the chance of heads or of being on the left.
- For four fair coins, the pattern counts are 1, 4, 6, 4, 1. Exactly two heads has probability 6/16 = 37.5%. That gives 37.5 expected in 100 trials. With seed 42, the program produced 40.
- For ideal-gas free expansion, ΔS = N k_B ln(V_final / V_initial). Starting in one quarter of the box gives ΔS = N k_B ln(4). The chance that all 20 particles are back in that quarter in one equilibrium snapshot is (1/4)^20 ≈ 9.1 × 10⁻¹³. That small probability illustrates why the gas is overwhelmingly likely to stay spread out at everyday scales.

Reference: Lumen Learning, Statistical Interpretation of Entropy and the Second Law of Thermodynamics
