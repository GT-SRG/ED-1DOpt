#------------------------------------------------------------------------------
# function:     getInterfaceConcs()                                           #
# Desctiption:  Equations to compute limiting current density, interfacical   #
#               concentrations, averages of the interfacial concentrations    #
#                                                                             #
# Input:        - m : Pyomo concrete model                                    #
#                                                                             #
# Output:       - m with interfacial concentrations added as components       #
#                                                                             #
#------------------------------------------------------------------------------

import pyomo.environ as pyo

def getInterfaceConcs(m):

    # Limiting current density at 4 Membrane/Channel Interfaces
    def iLimConcRuleCEM(m, L):
        return m.ShConcCEM[L]*(m.concOutConcentrateND[L]*m.scaleFacConc)*m.faraday*m.saltDiffConc/(2*m.thicknessConcentrate*(m.transCEM - m.transIonConc))
    m.iLimConcCEM = pyo.Expression(m.L, rule = iLimConcRuleCEM)
        
    def iLimDilRuleCEM(m, L):
        return m.ShDilCEM[L]*(m.concOutDiluteND[L]*m.scaleFacConc)*m.faraday*m.saltDiffDil/(2*m.thicknessDilute*(m.transCEM - m.transIonConc))
    m.iLimDilCEM = pyo.Expression(m.L, rule = iLimDilRuleCEM)

    def iLimConcRuleAEM(m, L):
        return m.ShConcAEM[L]*(m.concOutConcentrateND[L]*m.scaleFacConc)*m.faraday*m.saltDiffConc/(2*m.thicknessConcentrate*(m.transAEM - m.transIonDil))
    m.iLimConcAEM = pyo.Expression(m.L, rule = iLimConcRuleAEM)
        
    def iLimDilRuleAEM(m, L):
        return m.ShDilAEM[L]*(m.concOutDiluteND[L]*m.scaleFacConc)*m.faraday*m.saltDiffDil/(2*m.thicknessDilute*(m.transAEM - m.transIonDil))
    m.iLimDilAEM = pyo.Expression(m.L, rule = iLimDilRuleAEM)

    # Modified outlet concentrations at 4 Membrane/Channel Interfaces
    def concOutCEM_int_rule(m, L):
        return m.concOutConcentrateNDIntCEM[L] - m.concOutConcentrateND[L]*(1 + m.currentDensity[L]/m.iLimConcCEM[L]) == 0
    m.concOutCEM_int_cons = pyo.Constraint(m.L, rule=concOutCEM_int_rule)

    def concOutCEM_dil_int_rule(m, L):
        return m.concOutDiluteNDIntCEM[L] - m.concOutDiluteND[L]*(1 - m.currentDensity[L]/m.iLimDilCEM[L]) == 0
    m.concOutCEM_dil_cons = pyo.Constraint(m.L, rule=concOutCEM_dil_int_rule)

    def concOutAEM_int_rule(m, L):
        return m.concOutConcentrateNDIntAEM[L] - m.concOutConcentrateND[L]*(1 + m.currentDensity[L]/m.iLimConcAEM[L]) == 0
    m.concOutAEM_int_cons = pyo.Constraint(m.L, rule=concOutAEM_int_rule)

    def concOutAEM_dil_int_rule(m, L):
        return m.concOutDiluteNDIntAEM[L] - m.concOutDiluteND[L]*(1 - m.currentDensity[L]/m.iLimDilAEM[L]) == 0
    m.concOutAEM_dil_cons = pyo.Constraint(m.L, rule=concOutAEM_dil_int_rule)
