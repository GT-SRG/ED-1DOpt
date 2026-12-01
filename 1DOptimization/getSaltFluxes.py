#------------------------------------------------------------------------------
# function:     getSaltFluxes()                                               #
# Desctiption:  Function to compute molar, diffusive, and total salt fluxes   #
#                                                                             #
# Input:        - m : Pyomo concrete model                                    #
#                                                                             #
# Output:       - m with molar, diffusive and total salt fluxes added         #
#                                                                             #
#------------------------------------------------------------------------------

import pyomo.environ as pyo


def getSaltFluxes(m):
    
    def condFlux_rule(m, L):
        return (m.transCEM - (1 - m.transAEM))*(m.currentDensity[L]/m.faraday)     # unit : mol/(m^2-s)
    m.condFlux = pyo.Expression(m.L, rule=condFlux_rule)

    def diffFluxAEM_rule(m, L):
        return -(m.saltDiffAEM/m.thicknessAEM)*(m.concOutConcentrateNDIntAEM[L] - m.concOutDiluteNDIntAEM[L])*m.scaleFacConc   # unit : mol/(m^2-s)
    m.diffFluxAEM = pyo.Expression(m.L, rule=diffFluxAEM_rule)

    def diffFluxCEM_rule(m, L):
        return -(m.saltDiffCEM/m.thicknessCEM)*(m.concOutConcentrateNDIntCEM[L] - m.concOutDiluteNDIntCEM[L])*m.scaleFacConc
    m.diffFluxCEM = pyo.Expression(m.L, rule=diffFluxCEM_rule)

    def fluxIonsTotal_rule(m, L):
        return m.condFlux[L] + m.diffFluxAEM[L] + m.diffFluxCEM[L]
    m.fluxIonsTotal = pyo.Expression(m.L, rule=fluxIonsTotal_rule)