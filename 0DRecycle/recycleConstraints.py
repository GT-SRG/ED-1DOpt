###############################################################################
# function:     recycleConstraints()                                          #
# Desctiption:  Function to add constraints for recycle configuration         #
#                                                                             #
# Input:        - m : Pyomo concrete model                                    #
#                                                                             #
# Output:       - m with variables added as components                        #
#                                                                             #
###############################################################################

import pyomo.environ as pyo

def recycleConstraints(m):

    # computing total product flow
    def totalFlowConc(m):
        return m.flowOutTotalConc - (m.flowOutConcentrateND - m.flowOutRecycleND)*m.numCells*m.scaleFacFlow == 0
    m.consTotalFlowConc = pyo.Constraint(rule = totalFlowConc)

    # computing total product concentration
    def totalConcConc(m):
        return m.concOutTotalConc - m.concOutConcentrateND*m.scaleFacConc == 0
    m.consTotalConcConc = pyo.Constraint(rule = totalConcConc)

    # material balances around mixer 1
    def constraint1mixer1(m):
        # Mass balance
        return m.flowOutMixerND1 - m.flowSplit*m.flowIn/m.flowIn - m.flowOutRecycleND*m.scaleFacFlow*m.numCells/m.flowIn == 0
    m.constraint1mixer1 = pyo.Constraint(rule = constraint1mixer1)

    def constraint2mixer1(m):
        # Component balance
        return (m.flowOutMixerND1*m.concOutMixerND1) - m.flowSplit*m.flowIn*m.concIn/(m.flowIn*m.concIn) - m.flowOutRecycleND*m.numCells*m.concOutTotalConc*m.scaleFacFlow/(m.flowIn*m.concIn) == 0
    m.constraint2mixer1 = pyo.Constraint(rule = constraint2mixer1)


    # Expressions for inlet flows and concentrations after mixer and recycle
    m.flowInConcentrate    = pyo.Expression(expr = m.flowOutMixerND1*m.flowIn/m.numCells)
    m.flowInDilute         = pyo.Expression(expr = (1 - m.flowSplit)*m.flowIn/m.numCells)

    # concentrate inlet is computed based on the zero/non-zero flowInConcentrate
    m.concInConcentrate    = pyo.Param(initialize = m.concConcIn)   
    m.concInDilute         = pyo.Expression(expr = m.concIn)
