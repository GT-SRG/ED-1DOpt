#------------------------------------------------------------------------------
# function:     main()                                                        #
# Desctiption:  Main script file to generate data and create Figures          #
#                                                                             #
# Input:        -                                                             #
#                                                                             #
# Output:       - Excel sheet with various concentration targets,             #
#                 Figures of Optimization Results section in the paper        #
#------------------------------------------------------------------------------
import pyomo.environ as pyo
import pyomo.dae as pyodae
import numpy as np
import matplotlib.pyplot as plt
from pyomo.environ import TransformationFactory

# Import functions defined for ED Optimization
from solverUtils import getSolver, solveM, getSolution, getSolutionProfiles
from saveResultsToExcel import saveResultsToExcel

from getVars import getVars
from getParams import getParams
from getModelEqsED import getModelEqsED
from getCostEqsED import getCostEqsED

#-------------------------------------------------------------------------------------------

# Vector of concentration targets from 0.2 wt% N to 3.5 wt% N
x = np.linspace(0.2*10**4, 3.5*10**4, 20)

# Discretization parameters
nfe = 15
ncp = 4

# Initiate dictionary to store data
fullResults1 = []
fullResults2 = []

        
for j in range(len(x)):
    
    # Initializing the model
    m = pyo.ConcreteModel()

    m.L = pyodae.ContinuousSet(bounds=(0, 1))
    
    # Get all the variables
    getVars(m, x[j])
    
    # Get all the parameters
    getParams(m)
    
    # Get all model equations
    getModelEqsED(m)

    def totalCurrentRule(m):
        return m.I_profile[m.L.last()]
    m.I = pyo.Expression(rule=totalCurrentRule)
    
    # Get all cost equations
    getCostEqsED(m)
    
    # Modify concentration target 
    del m.constraint7       # Delete concentration target constraint
    
    def constraint7(m):     # Add concentration target constraint
        # concentration target of the concentrate
        return m.concOutConcentrateND[m.L.last()] - x[j]/(m.scaleFacConc*m.molweightN) == 0
    m.constraint7 = pyo.Constraint(rule = constraint7)
    
    discretizer = TransformationFactory('dae.collocation')
    discretizer.apply_to(m, nfe=nfe, ncp=ncp, wrt=m.L, scheme='LAGRANGE-RADAU')     

    # Get solver
    solver = getSolver('ipopt', tol=1e-4)
    solver = getSolver('baron', tol=1e-4)

    # Solve
    results = solveM(m, solver)

    # Extract results
    resultDict1 = getSolution(m, results)

    resultDict2 = getSolutionProfiles(m, results)

    # Append results for all values to print to excel
    fullResults1.append(resultDict1)
    fullResults2.append(resultDict2)
    
    
# Save all results to Excel
saveResultsToExcel(results = fullResults1, resultsFile = "EDResults1.xlsx", sheetName="Sheet1")
saveResultsToExcel(results = fullResults2, resultsFile = "EDResults2.xlsx", sheetName="Sheet1")

#--------------------------------------------------------------------------------------------

# # Variables to plot
concConcOut   = np.array([i['concOutConcentrate'] for i in fullResults1])
eosmWaterFlux = np.array([i['eosmWaterFlux']      for i in fullResults1])
osmFlux       = np.array([i['osmFlux']            for i in fullResults1])
capex         = np.array([i['capex']              for i in fullResults1])
opex          = np.array([i['opex']               for i in fullResults1])
totalCost     = np.array([i['totalCost']          for i in fullResults1])
curr          = np.array([i['curr']               for i in fullResults1])
currDens      = np.array([i['currDens']           for i in fullResults1])
flowSplit     = np.array([i['flowSplit']          for i in fullResults1])
memArea       = np.array([i['memArea']            for i in fullResults1])
#---------------------------------------------------------------------------------------------


# Plots to visualize the variations in different variables

# Osmotic Flux and Electro-osmotic Flux vs Product Concentration
# fig1, ax1 = plt.subplots()
# ax1.set_xlabel('Product Concentration (wt% N)', fontsize=14)
# ax1.set_ylabel(r'Water Flux ($10^{-5}$kg/$\text{m}^2$s)', fontsize=14)
# ax1.plot(concConcOut, osmFlux      *1e5, label='Osmotic Water Flux', linewidth=2, color='red', linestyle='--')
# ax1.plot(concConcOut, eosmWaterFlux*1e5, label='Electroosmotic Water Flux', linewidth=2, color='darkblue', linestyle=':')
# ax1.tick_params(axis='x', labelsize=14)
# ax1.tick_params(axis='y', labelsize=14)
# ax1.legend(fontsize=12)
# plt.grid(True, axis='both')
# fig1.tight_layout()
# plt.show()
# # fig1.savefig('OsmEosmvswtN.eps', dpi=1200)


# # Current and Current Density vs Product Concentration
# fig2, ax2 = plt.subplots()
# color = 'red'
# ax2.set_xlabel('Product Concentration (wt% N)', fontsize=15)
# ax2.set_ylabel(r'Current Density (A/$\text{m}^2$)', color=color, fontsize=15)
# ax2.plot(concConcOut, currDens, color=color,linewidth=2, linestyle='--')
# ax2.tick_params(axis='x', labelsize=14)
# ax2.tick_params(axis='y', labelcolor=color, labelsize=14)
# plt.grid(True, axis='both')
# fig2.tight_layout()

# ax3 = ax2.twinx()  # instantiate a second Axes that shares the same x-axis

# color = 'darkblue'
# ax3.set_ylabel('Current (A)', color=color, fontsize=15)  # we already handled the x-label with ax1
# ax3.plot(concConcOut, curr, color=color,linewidth=2, linestyle=':')
# ax3.tick_params(axis='y', labelcolor=color, labelsize=14)
# ax3.set_ylim(10, 40)
# fig2.tight_layout()  # otherwise the right y-label is slightly clipped
# plt.show()
# # fig2.savefig('iIvswtN.eps', dpi=1200)

 
# # FeedSplit and Membrane Area vs Product Concentration
# fig3, ax4 = plt.subplots()#figsize = (8.25/1.25, 5.5/1.25))
# ax4.set_xlabel('Product Concentration (wt% N)', fontsize=15)
# ax4.set_ylabel(r'Feed Split ($S_{\text{flow}}$)', fontsize=15, color='red')
# ax4.plot(concConcOut, flowSplit, color='red', linewidth = 2, linestyle='--')
# ax4.tick_params(axis='x', labelsize=15)
# ax4.tick_params(axis='y', labelcolor='red', labelsize=15)
# plt.grid(True, axis='both')
# fig3.tight_layout()

# ax5 = ax4.twinx()  # instantiate a second Axes that shares the same x-axis

# ax5.set_ylabel(r'Membrane Area ($\text{m}^2$)', fontsize=15, color='darkblue')  # we already handled the x-label with ax1
# ax5.plot(concConcOut, memArea, color='darkblue', linewidth = 2, linestyle=':')
# ax5.set_ylim(10, 120)
# ax5.tick_params(axis='y', labelcolor='darkblue', labelsize=15)
# plt.tight_layout()  # otherwise the right y-label is slightly clipped
# plt.show()
# # fig3.savefig('flowSplitmemAreavswtN.eps', dpi=1200)


# # Capex, Opex and Total Cost vs Product Concentration
# fig4, ax6 = plt.subplots() 
# ax6.plot(concConcOut, capex, label = 'Total Cost', linewidth = 2, linestyle='-')
# ax6.plot(concConcOut, opex , label = 'Operating Cost', linewidth = 2, linestyle=':', color='red')
# ax6.plot(concConcOut, totalCost, label = 'Capital Cost', linewidth = 2, linestyle='--', color='darkgreen')
# ax6.set_xlabel('Product Concentration (wt% N)', fontsize=15)
# ax6.set_ylabel('Cost ($/t-N)', fontsize=15)
# plt.legend()
# plt.legend(fontsize=15)
# plt.grid(True)
# ax6.tick_params(axis='both', which='major', labelsize=15)
# plt.tight_layout()
# # fig4.savefig('allcostsvswtN.eps', dpi=1200)