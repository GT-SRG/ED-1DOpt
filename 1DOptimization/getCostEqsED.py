#------------------------------------------------------------------------------
# function:     getCostEqsED()                                                #
# Desctiption:  Function to compute all components of costs incurred in a     #
#               electrodialysis process (ED)                                  #
#                                                                             #
# Input:        - m : Pyomo concrete model                                    #
#                                                                             #
# Output:       - m with cost equations added as components                   #
#                                                                             #
#------------------------------------------------------------------------------

import pyomo.environ as pyo
import pyomo.dae as pyodae

def getCostEqsED(m):
    
    # Capital costs
    m.capex1 = (6800*m.memLength*m.memWidth)  # Capital cost of electrodes and electrode chamber membranes
    m.capex2 = (2*100*(m.numCells - 2)*m.memLength*m.memWidth)   # Capital cost of all membranes
    
    ###############################################################################
    
    # Opex - Electricity
    # Defining total voltage
    m.voltBlank = m.resBlank*m.I/(m.memLength*m.memWidth)
    m.voltTotal = m.voltBlank + m.numCells*m.voltCellPair

    # Operating Cost 1 - Electrical cost of operating the cell
    m.opex1 = m.costElec*(24*10**-3)*m.voltTotal*m.I*m.daysOperation
    
    ###############################################################################
    
    # Opex - Pressure Drop
    def presDrop1Rule(m, l):
        return m.densityManure*m.fConc[l]*l*m.memLength*m.uConc[l]**2/(4*m.thicknessConcentrate) 
    m.presDrop1 = pyo.Expression(m.L, rule=presDrop1Rule)

    def presDrop2Rule(m, l):
        return m.densityManure*m.fDil[l]*l*m.memLength*m.uDil[l]**2/(4*m.thicknessDilute) 
    m.presDrop2 = pyo.Expression(m.L, rule=presDrop2Rule)

    def opex2Rule(m, l):
        return m.costElec*(24*10**-3)*((m.presDrop1[l]*m.flowOutConcentrateND[l]) + (m.presDrop2[l]*m.flowOutDiluteND[l]))*m.scaleFacFlow*m.numCells*m.daysOperation
    m.opex2 = pyo.Expression(m.L, rule=opex2Rule)
    
    ###############################################################################
    
    # Total tons of product produced over the course of operating period
    def tonsperDayRule(m, l):
        return (m.concOutConcentrateND[l]*m.scaleFacConc*m.flowOutConcentrateND[l]*m.scaleFacFlow*m.numCells*m.molweightN*(10**-6)*86400)
    m.tonsperDay = pyo.Expression(m.L, rule=tonsperDayRule)

    def sellPriceRule(m, l):
        return 500*(m.concOutConcentrateND[l]*m.scaleFacConc*m.flowOutConcentrateND[l]*m.scaleFacFlow*m.numCells*m.molweightN*(10**-6)*m.daysOperation*86400)
    m.SellPrice = pyo.Expression(m.L, rule=sellPriceRule)
    
    ###############################################################################
    
    def objectiveRule(m):
        return (m.capex1 + m.capex2 + m.opex1 + m.opex2[m.L.last()])/(m.SellPrice[m.L.last()]/500)
        # return 0
    m.objective = pyo.Objective(rule=objectiveRule, sense=pyo.minimize)

    