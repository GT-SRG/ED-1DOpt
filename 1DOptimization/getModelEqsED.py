#------------------------------------------------------------------------------
# function:     saveResultsToExcel()                                          #
# Desctiption:  Function to define ED model equations                         #
#               Material balances, component balances, voltage algebraic eq   #
#                                                                             #
# Input:        - m : Pyomo concrete model                                    #
#                                                                             #
# Output:       - m with all model equations                                  #
#                                                                             #
#------------------------------------------------------------------------------

import pyomo.environ as pyo
from getDimLessNumbers import getDimLessNumbers
from getInterfaceConcs import getInterfaceConcs
from getSaltFluxes     import getSaltFluxes
from getWaterFluxes    import getWaterFluxes
from getResistances    import getResistances

#------------------------------------------------------------------------------


def getModelEqsED(m):    
    
    # First get salt and water flux expressions
    getSaltFluxes(m)
    getWaterFluxes(m)

    # Get the dimensionless numbers
    getDimLessNumbers(m)

    # Get interfacial concentrations and their averages
    getInterfaceConcs(m)

    # Get Resistances
    getResistances(m) 
    
    # 1-D DAE constraints
    def constraint1(m, L):
        # mass balance of the concentrate channel
        return m.dflowOutConcentrateNDdL[L] - m.memLength*m.memWidth*m.fluxWaterTotal[L]/m.scaleFacFlow - (m.memLength*m.memWidth*m.molweightNH4Cl*0.001/m.densityH2O)*m.fluxIonsTotal[L]/m.scaleFacFlow == 0
    m.constraint1 = pyo.Constraint(m.L, rule = constraint1)

    def constraint2(m, L):
        # mass balance of the dilute channel
        return m.dflowOutDiluteNDdL[L] + m.memLength*m.memWidth*m.fluxWaterTotal[L]/m.scaleFacFlow + (m.memLength*m.memWidth*m.molweightNH4Cl*0.001/m.densityH2O)*m.fluxIonsTotal[L]/m.scaleFacFlow == 0
    m.constraint2 = pyo.Constraint(m.L, rule = constraint2)

    def constraint3(m, L):
        # mole balance of concentrate channel
        return m.dmoleOutConcentrateNDdL[L] - m.memLength*m.memWidth*m.fluxIonsTotal[L]/(m.scaleFacFlow*m.scaleFacConc) == 0
    m.constraint3 = pyo.Constraint(m.L, rule = constraint3)

    def constraint4(m, L):
        # mole balance of dilute channel
        return m.dmoleOutDiluteNDdL[L] + m.memLength*m.memWidth*m.fluxIonsTotal[L]/(m.scaleFacFlow*m.scaleFacConc) == 0
    m.constraint4 = pyo.Constraint(m.L, rule = constraint4)

    def constraint5(m, L):
        # Electrical equation for a single cell pair
        return m.voltCellPair - m.voltNonOhmic[L] - m.resOhmic[L]*(m.currentDensity[L]) == 0
    m.constraint5 = pyo.Constraint(m.L, rule = constraint5)

    # Total current ODE along the channel: dI/dL = memLength*memWidth*i(L)
    def currentBalanceRule(m, L):
        return m.dIdL[L] - m.memLength*m.memWidth*m.currentDensity[L] == 0
    m.currentBalance = pyo.Constraint(m.L, rule=currentBalanceRule)

    def constraint6(m):
        # concentration target of the Dilute
        return m.concOutDiluteND[m.L.last()] - 0.04*10**4/(m.scaleFacConc*m.molweightN) == 0
    m.constraint6 = pyo.Constraint(rule = constraint6)

    def constraint7(m):
        # concentration target of the concentrate  
        return m.concOutConcentrateND[m.L.last()] - 3*10**4/(m.scaleFacConc*m.molweightN) == 0
    m.constraint7 = pyo.Constraint(rule = constraint7)

    def constraint9CEM(m,L):
        # limiting current constraint along the length 
        return m.currentDensity[L]/m.iLimDilCEM[L] - 1 <= 0
    m.constraint9CEM = pyo.Constraint(m.L, rule = constraint9CEM)

    def constraint9AEM(m,L):
        # limiting current constraint along the length
        return m.currentDensity[L]/m.iLimDilAEM[L] - 1 <= 0
    m.constraint9AEM = pyo.Constraint(m.L, rule = constraint9AEM)

    def dmolConcCons(m, L):
        # differential version of the equation to relate molar and concentration flow rates
        return m.dmoleOutConcentrateNDdL[L] - m.concOutConcentrateND[L]*m.dflowOutConcentrateNDdL[L] - m.dconcOutConcentrateNDdL[L]*m.flowOutConcentrateND[L] == 0
    m.constraint13 = pyo.Constraint(m.L, rule = dmolConcCons)

    def dmolDilCons(m, L):
        # differential version of the equation to relate molar and concentration flow rates
        return m.dmoleOutDiluteNDdL[L] - m.concOutDiluteND[L]*m.dflowOutDiluteNDdL[L] - m.dconcOutDiluteNDdL[L]*m.flowOutDiluteND[L] == 0
    m.constraint14 = pyo.Constraint(m.L, rule = dmolDilCons)

    # Initial conditions at L = 0
    def init_concDil_rule(m):
        return m.concOutDiluteND[m.L.first()] - m.concInDilute/m.scaleFacConc == 0
    m.init_concDil = pyo.Constraint(rule=init_concDil_rule)

    def init_concConc_rule(m):  # complimentarity initial condition for concentrate concentration
        return m.flowInConcentrate*(m.concOutConcentrateND[m.L.first()] - m.concInConcentrate/m.scaleFacConc) == 0
    m.init_concConc = pyo.Constraint(rule=init_concConc_rule)

    def init_flowConc_rule(m):
        return m.flowOutConcentrateND[m.L.first()] - m.flowInConcentrate/m.scaleFacFlow == 0
    m.init_flowConc = pyo.Constraint(rule=init_flowConc_rule)

    def init_flowDil_rule(m):
        return m.flowOutDiluteND[m.L.first()] - m.flowInDilute/m.scaleFacFlow == 0
    m.init_flowDil = pyo.Constraint(rule=init_flowDil_rule)

    def init_moleConc_rule(m):
        return m.moleOutConcentrateND[m.L.first()] - m.moleInConcentrate/(m.scaleFacFlow*m.scaleFacConc) == 0
    m.init_moleConc = pyo.Constraint(rule=init_moleConc_rule)

    def init_moleDil_rule(m):
        return m.moleOutDiluteND[m.L.first()] - m.moleInDilute/(m.scaleFacFlow*m.scaleFacConc) == 0
    m.init_moleDil = pyo.Constraint(rule=init_moleDil_rule)

    # Initial condition for current profile (I(0) = 0)
    def init_I_rule(m):
        return m.I_profile[m.L.first()] == 0
    m.init_I0 = pyo.Constraint(rule=init_I_rule)