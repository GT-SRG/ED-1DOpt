#--------------------------------------------------------------------------------------
# function:     getWaterFluxes()                                                      #
# Desctiption:  Function to compute osmotic, electroosmotic, and total water fluxes   #
#                                                                                     #
# Input:        - m : Pyomo concrete model                                            #
#                                                                                     #
# Output:       - m with osmotic, electroosmotic, and total water fluxes added        #
#                                                                                     #
#--------------------------------------------------------------------------------------

import pyomo.environ as pyo


def getWaterFluxes(m):
    # Osmotic water flux across both CEM and AEM membranes
    def osmWaterFluxAEM_rule(m, L):
        return m.waterPermAEM*m.vantHoffNumber*m.Rg*m.temp*(m.osmoticCoeff*(m.concOutConcentrateNDIntAEM[L] - m.concOutDiluteNDIntAEM[L]))*m.scaleFacConc   # unit : m3/m2.s
    m.osmWaterFluxAEM = pyo.Expression(m.L, rule=osmWaterFluxAEM_rule)

    def osmWaterFluxCEM_rule(m, L):
        return m.waterPermCEM*m.vantHoffNumber*m.Rg*m.temp*(m.osmoticCoeff*(m.concOutConcentrateNDIntCEM[L] - m.concOutDiluteNDIntCEM[L]))*m.scaleFacConc   # unit : m3/m2.s
    m.osmWaterFluxCEM = pyo.Expression(m.L, rule=osmWaterFluxCEM_rule)

    # Electro-osmotic water flux
    def eosmWaterFlux_rule(m, L):
        return m.waterTransNumber*m.fluxIonsTotal[L]*m.molweightH2O/m.densityH2O
    m.eosmWaterFlux = pyo.Expression(m.L, rule=eosmWaterFlux_rule)

    # Total water flux
    def fluxWaterTotal_rule(m, L):
        return m.osmWaterFluxAEM[L] + m.osmWaterFluxCEM[L] + m.eosmWaterFlux[L]
    m.fluxWaterTotal = pyo.Expression(m.L, rule=fluxWaterTotal_rule)