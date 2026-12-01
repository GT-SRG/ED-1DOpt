#------------------------------------------------------------------------------
# function:     getDimLessNumbers()                                           #
# Desctiption:  Equations to compute velocity, Reynolds Number, Schmidt       #
#               Number in both concentrate and dilute channels                #
#               Sherwood Numbers of (CEM/Concentrate), (AEM/Concentrate),     #
#               (CEM/Dilute), and (AEM/Dilute)                                #
#                                                                             #
# Input:        - m : Pyomo concrete model                                    #
#                                                                             #
# Output:       - m with Dimension-less numbers added as components           #
#                                                                             #
#------------------------------------------------------------------------------

import pyomo.environ as pyo
from getSaltFluxes  import getSaltFluxes
from getWaterFluxes import getWaterFluxes


def getDimLessNumbers(m): 

    def uConcRule(m, L):  # modified velocity to include transmembrane fluxes
        return (m.flowOutConcentrateND[L]*m.scaleFacFlow + m.memWidth*m.memLength*m.fluxWaterTotal[L] + (m.memWidth*m.memLength*m.molweightNH4Cl*0.001/m.densityH2O)*m.fluxIonsTotal[L])/(m.memWidth*m.thicknessConcentrate)
    m.uConc = pyo.Expression(m.L, rule = uConcRule)

    def uDilRule(m, L):
        return m.flowOutDiluteND[L]*m.scaleFacFlow/(m.memWidth*m.thicknessDilute)
    m.uDil = pyo.Expression(m.L, rule = uDilRule)

    def ReConcRule(m, L):
        return m.densityManure*m.uConc[L]*(2*m.thicknessConcentrate)/m.viscosityManure 
    m.ReConc = pyo.Expression(m.L, rule = ReConcRule)

    def ReDilRule(m, L):
        return m.densityManure*m.uDil[L]*(2*m.thicknessDilute)/m.viscosityManure 
    m.ReDil = pyo.Expression(m.L, rule = ReDilRule)

    def fConcRule(m, L):
        return 1400/m.ReConc[L]
    m.fConc = pyo.Expression(m.L, rule = fConcRule)

    def fDilRule(m, L):
        return 104.5/(m.ReDil[L]**0.37)
    m.fDil = pyo.Expression(m.L, rule = fDilRule)
    
    # Schmidt number
    def ScConcRule(m, L):
        return m.viscosityManure/(m.densityManure*m.saltDiffConc)
    m.ScConc = pyo.Expression(m.L, rule = ScConcRule)

    def ScDilRule(m, L):
        return m.viscosityManure/(m.densityManure*m.saltDiffDil )
    m.ScDil = pyo.Expression(m.L, rule = ScDilRule)

    # Sherwood number
    def ShConcRuleCEM(m, L):
        return 0.29*(m.ReConc[L]**0.5)*(m.ScConc[L]**0.33)
    m.ShConcCEM = pyo.Expression(m.L, rule = ShConcRuleCEM)

    def ShDilRuleCEM(m, L):
        return 0.29*(m.ReDil[L]**0.5)*(m.ScDil[L]**0.33)
    m.ShDilCEM = pyo.Expression(m.L, rule = ShDilRuleCEM)

    def ShConcRuleAEM(m, L):
        return 0.29*(m.ReConc[L]**0.5)*(m.ScConc[L]**0.33)
    m.ShConcAEM = pyo.Expression(m.L, rule = ShConcRuleAEM)

    def ShDilRuleAEM(m, L):
        return 0.29*(m.ReDil[L]**0.5)*(m.ScDil[L]**0.33)
    m.ShDilAEM = pyo.Expression(m.L, rule = ShDilRuleAEM)
