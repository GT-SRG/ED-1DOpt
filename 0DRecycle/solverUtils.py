###############################################################################
# function:     solverUtils()                                                 #
# Desctiption:  Function to load the pyomo solver, solve the problem and      #
#               read the results from the solved model (m)                    #
#                                                                             #
# Input:        - m : Pyomo concrete model                                    #
#                                                                             #
# Output:       - solver, results, result                                     #
#                                                                             #
###############################################################################
import pyomo.environ as pyo


# Define solver to solve the optimization problem
def getSolver(solverName, tol):
    if solverName.lower() == 'ipopt':
        solver = pyo.SolverFactory('ipopt', options={'tol': tol, 'constr_viol_tol': 0.1*tol})
    elif solverName.lower() == 'baron':
        solver = pyo.SolverFactory('baron', options={'MaxTime': 50, 'EpsA': tol, 'AbsConFeasTol': 0.1*tol, 'TDo':0}, executable = r'C:\baron\baron.exe')
    return solver

###############################################################################


# Define solve statement
def solveM(m, solver):
    results = solver.solve(m, tee = True)
    return results

###############################################################################


# Define function to extract the solution from the solved m
def getSolution(m, results):
    
    result = {}
  
    result['memLength']                  = pyo.value(m.memLength)
    result['memWidth']                   = pyo.value(m.memWidth)
    result['memArea']                    = pyo.value(m.memLength)*pyo.value(m.memWidth)*m.numCells
    result['currDens']                   = pyo.value(m.I)/(pyo.value(m.memLength)*pyo.value(m.memWidth))
    result['curr']                       = pyo.value(m.I)
    result['flowSplit']                  = pyo.value(m.flowSplit)
    result['thicknessConcentrate']       = pyo.value(m.thicknessConcentrate)
    result['thicknessDilute']            = pyo.value(m.thicknessDilute)
    result['concInConcentrate']          = pyo.value(m.concConcIn)*m.molweightN/10**4
    result['concInConcentratePrime']     = pyo.value(m.concConcInPrime) # unit is (1/m)*(mol/m3)
    result['concInDilute']               = pyo.value(m.concInDilute)*m.molweightN/10**4
    result['concOutConcentrate']         = pyo.value(m.concOutConcentrateND)*m.scaleFacConc*m.molweightN/10**4
    result['concOutDilute']              = pyo.value(m.concOutDiluteND)*m.scaleFacConc*m.molweightN/10**4
    result['concOutTotalConc']           = pyo.value(m.concOutTotalConc)*m.molweightN
    result['concOutConcentrateIntCEM']   = pyo.value(m.concOutConcentrateNDIntCEM)*m.scaleFacConc*m.molweightN/10**4
    result['concOutDiluteIntCEM']        = pyo.value(m.concOutDiluteNDIntCEM)*m.scaleFacConc*m.molweightN/10**4
    result['concOutConcentrateIntAEM']   = pyo.value(m.concOutConcentrateNDIntAEM)*m.scaleFacConc*m.molweightN/10**4
    result['concOutDiluteIntAEM']        = pyo.value(m.concOutDiluteNDIntAEM)*m.scaleFacConc*m.molweightN/10**4
    result['flowInConcentrate']          = pyo.value(m.flowInConcentrate)*(1000*24*60*60)*m.numCells
    result['flowInDilute']               = pyo.value(m.flowInDilute)*(1000*24*60*60)*m.numCells
    result['flowOutConcentrate']         = pyo.value(m.flowOutConcentrateND)*m.scaleFacFlow*m.numCells*1000*24*60*60
    result['flowOutDilute']              = pyo.value(m.flowOutDiluteND)*m.scaleFacFlow*m.numCells*1000*24*60*60
    result['flowRecycle']                = pyo.value(m.flowOutRecycleND)*m.scaleFacFlow*(1000*24*60*60)*m.numCells
    result['flowOutTotalConc']           = pyo.value(m.flowOutTotalConc)*(1000*24*60*60)
    result['voltCellPair']               = pyo.value(m.voltCellPair)
    result['voltTotal']                  = m.resBlank*pyo.value(m.I) +  pyo.value(m.voltCellPair)*m.numCells
    result['tonsNTotal']                 = pyo.value(m.tonsperDay) * 7 * 365
    result['kgperDay']                   = pyo.value(m.tonsperDay) * 1000
    result['recovery']                   = result['kgperDay']*100/(m.flowIn*(1000*24*60*60)*m.concIn*m.molweightN*(10**(-6)))
    result['capex1']                     = pyo.value(m.capex1)/ result['tonsNTotal']
    result['capex2']                     = pyo.value(m.capex2)/ result['tonsNTotal']
    result['capex']                      = result['capex1'] + result['capex2']
    result['opex1']                      = pyo.value(m.opex1)/ result['tonsNTotal']
    result['opex2']                      = pyo.value(m.opex2)/ result['tonsNTotal']
    result['opex']                       = result['opex1'] + result['opex2']
    result['totalCost']                  = result['capex'] + result['opex']
    result['voltTotal']                  = m.resBlank*pyo.value(m.I) +  pyo.value(m.voltCellPair)*m.numCells
    result['presDrop1']                  = pyo.value(m.presDrop1) / 10**5
    result['presDrop2']                  = pyo.value(m.presDrop2) / 10**5
    result['optTotalCost']               = pyo.value(m.obj)
    result['osmFlux']                    = pyo.value(m.osmWaterFluxAEM + m.osmWaterFluxCEM)*m.numCells*1000*24*60*60*m.densityH2O
    result['eosmWaterFlux']              = pyo.value(m.eosmWaterFlux)*m.numCells*1000*24*60*60*m.densityH2O
    result['statusVector']               = [results.solver.termination_condition]
    result['totPower']                   = pyo.value(m.I)*(m.resBlank*pyo.value(m.I) +  pyo.value(m.voltCellPair)*m.numCells) + m.numCells*pyo.value((m.presDrop1*((m.flowOutConcentrateND*m.scaleFacFlow + m.flowInConcentrate)/2) + m.presDrop2*((m.flowOutDiluteND*m.scaleFacFlow + m.flowInDilute)/2)))
    result['eosmWaterFlux']              = (pyo.value(m.I)*(m.resBlank*pyo.value(m.I) +  pyo.value(m.voltCellPair)*m.numCells) + m.numCells*pyo.value((m.presDrop1*((m.flowOutConcentrateND*m.scaleFacFlow + m.flowInConcentrate)/2) + m.presDrop2*((m.flowOutDiluteND*m.scaleFacFlow + m.flowInDilute)/2))))*24*0.001/(result['kgperDay'])    
    result['massBalanceCheck']           = result['flowOutTotalConc'] + result['flowOutDilute'] - 192555
    result['nitrBalanceCheck']           = ((result['concOutTotalConc']*result['flowOutTotalConc'] + result['concOutDilute']*10**4*result['flowOutDilute']) - 192555*1366)/10**6  # units in kg/day

    return result