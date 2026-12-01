#------------------------------------------------------------------------------
# function:     recycleConstraints()                                          #
# Desctiption:  Function to load the outer recycle material balance           #
#                                                                             #
# Input:        - m : Pyomo concrete model                                    #
#                                                                             #
# Output:       - m with all parameters                                       #
#                                                                             #
#------------------------------------------------------------------------------
import pyomo.environ as pyo

def recycleConstraints(m):

    def constraint1mixer1(m):
        # Mass balance
        return m.flowOutMixerND1 - m.flowSplit*m.flowIn/m.flowIn - m.flowOutRecycleND*m.scaleFacFlow*m.numCells/m.flowIn == 0
    m.constraint1mixer1 = pyo.Constraint(rule = constraint1mixer1)

    def constraint2mixer1(m):
        # Component balance
        return (m.flowOutMixerND1*m.concOutMixerND1) - m.flowSplit*m.flowIn*m.concIn/(m.flowIn*m.concIn) - m.flowOutRecycleND*m.numCells*m.concOutTotalConc*m.scaleFacFlow/(m.flowIn*m.concIn) == 0
    m.constraint2mixer1 = pyo.Constraint(rule = constraint2mixer1)

    def recycleFlow(m):
        return m.flowOutRecycleND - m.flowOutConcentrateND[m.L.last()] <= 0
    m.consRecycleFlow = pyo.Constraint(rule = recycleFlow)

    def totalConcConc(m):
        return m.concOutTotalConc - m.concOutConcentrateND[m.L.last()]*m.scaleFacConc == 0
    m.consTotalConcConc = pyo.Constraint(rule = totalConcConc)

    def totalFlowConc(m):
        return m.flowOutTotalConc - (m.flowOutConcentrateND[m.L.last()] - m.flowOutRecycleND)*m.numCells*m.scaleFacFlow == 0
    m.consTotalFlowConc = pyo.Constraint(rule = totalFlowConc)

    m.flowInConcentrate    = pyo.Expression(expr = m.flowOutMixerND1*m.flowIn/m.numCells)
    m.flowInDilute         = pyo.Expression(expr = (1 - m.flowSplit)*m.flowIn/m.numCells)

    m.concInConcentrate    = pyo.Expression(expr = m.concOutMixerND1*m.concIn)
    m.concInDilute         = pyo.Expression(expr = m.concIn)

    m.moleInConcentrate    = pyo.Expression(expr = m.flowInConcentrate*m.concInConcentrate)
    m.moleInDilute         = pyo.Expression(expr = m.flowInDilute     *m.concInDilute     )