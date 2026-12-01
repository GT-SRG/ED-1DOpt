#------------------------------------------------------------------------------
# function:     getResistances()                                              #
# Desctiption:  Function to compute ohmic, nonohmic resistances               #
#                                                                             #
# Input:        - m : Pyomo concrete model                                    #
#                                                                             #
# Output:       - m with ohmic, nonohmic, totalOhmic, and totalNonOhmic       #
#                 resistances added as components                             #
#                                                                             #
#------------------------------------------------------------------------------
import pyomo.environ as pyo


def getResistances(m):
    
    # Constraint to add the equation of resistance in the concentrate channel
    def resConcentrate_rule(m, L):
        return m.resConcentrate[L]*m.conducConcentrate*m.concOutConcentrateND[L]*m.scaleFacConc - m.thicknessConcentrate == 0
    m.resConcentrateConst = pyo.Constraint(m.L, rule = resConcentrate_rule)
    
    # Constraint to add the equation of resistance in the dilute channel
    def resDilute_rule(m, L):
        return m.resDilute[L]*m.conducDilute*m.concOutDiluteND[L]*m.scaleFacConc - m.thicknessDilute == 0
    m.resDiluteConst = pyo.Constraint(m.L, rule = resDilute_rule)
    
    # Constraint to add the equation of Donnan potential in the CEM
    def voltNonOhmicCEM_rule(m, L):
        return pyo.exp(m.voltNonOhmicCEM[L]*m.faraday/(m.permSelCEM*m.Rg*m.temp))*m.concOutDiluteNDIntCEM[L] - m.concOutConcentrateNDIntCEM[L] == 0   
    m.voltNonOhmicCEMConst = pyo.Constraint(m.L, rule=voltNonOhmicCEM_rule)
    
    # Constraint to add the equation of Donnan potential in the AEM
    def voltNonOhmicAEM_rule(m, L):
        return pyo.exp(m.voltNonOhmicAEM[L]*m.faraday/(m.permSelAEM*m.Rg*m.temp))*m.concOutDiluteNDIntAEM[L] - m.concOutConcentrateNDIntAEM[L] == 0
    m.voltNonOhmicAEMConst = pyo.Constraint(m.L, rule=voltNonOhmicAEM_rule)
    
    # Total Ohmic resistance
    def resOhmic_rule(m, L):
        return m.resConcentrate[L] + m.resDilute[L] + m.resCEM + m.resAEM
    m.resOhmic = pyo.Expression(m.L, rule=resOhmic_rule)

    # Total Nonohmic voltage
    def voltNonOhmic_rule(m, L):
        return m.voltNonOhmicCEM[L] + m.voltNonOhmicAEM[L]
    m.voltNonOhmic = pyo.Expression(m.L, rule=voltNonOhmic_rule)