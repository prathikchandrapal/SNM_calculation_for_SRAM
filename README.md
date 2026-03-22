# SNM_calculation_for_SRAM
Python script to plot the butterfly curve from the extracted .csv files and to plot squares on both lobes. Code also indicates the square length with mim value as the SNM value. Algorithm calculates the largest distance between the curves and plots a square by keeping that distance as its diagnol

What is Static Noise Margin (SNM)?                  
Static Noise Margin is the maximum amount of DC noise voltage that an SRAM bit cell can tolerate at its storage nodes without flipping its stored data. It is the single most important metric for quantifying the read stability and hold stability of a 6T SRAM cell.
Numerically, SNM is defined as the side length of the largest square that can be inscribed inside each lobe of the butterfly curve — a graphical method introduced by Seevinck et al. in 1987 that remains the industry standard today.

The Butterfly Curve Method             
The butterfly curve is constructed by overlaying the voltage transfer characteristics (VTC) of the two cross-coupled inverters in the SRAM cell:          
Curve 1: VTC of inverter 1 — Q2 output as a function of Q1 input (Q2 vs Q1BH)             
Curve 2: VTC of inverter 2 — Q1 output as a function of Q2 input, plotted on transposed axes (Q1B vs Q2H)               
The two curves form a figure-eight (butterfly) shape with two lobes. Each lobe encloses one stable operating point of the cell. The three intersections of the two curves correspond to:              
Two stable equilibria (the two corners of the butterfly, representing logic '0' and logic '1')          
One unstable equilibrium (the center crossing point, representing the metastable state)           
SNM is computed per lobe by sweeping a 45°-tilted line across the lobe and finding the maximum perpendicular distance between the two curves — the diagonal of the largest inscribed square. The SNM of the cell is the minimum of the two lobe SNMs, since the weaker lobe determines stability.

This Tool:
This repository implements the SNM extraction algorithm in Python:
1. Loads two butterfly curve CSV files (SPICE/Spectre simulation output)
2. Builds smooth interpolators for both VTC curves
3. Finds the unstable equilibrium crossing point
4. Sweeps 45°-tilted lines through each lobe independently
5. Maximises the inscribed square diagonal for each lobe
6. Reports SNM = min(Lobe A, Lobe B) and plots the result
Dependencies: numpy, scipy, matplotlib, pandas — all standard, no install needed in Google Colab.

Expected Results:

<img width="676" height="690" alt="download" src="https://github.com/user-attachments/assets/72a85b79-e0f0-419b-9072-043b0d835986" />
