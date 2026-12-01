#------------------------------------------------------------------------------
# function:     solverUtils()                                                 #
# Desctiption:  Function to load the pyomo solver, solve the problem and      #
#               read the results from the solved model (m)                    #
#                                                                             #
# Input:        - m : Pyomo concrete model                                    #
#                                                                             #
# Output:       - solver, results, result                                     #
#                                                                             #
#------------------------------------------------------------------------------
import pyomo.environ as pyo
import numpy as np


# Define solver to solve the optimization problem
def getSolver(solverName, tol):
    if solverName.lower() == 'ipopt':
        solver = pyo.SolverFactory('ipopt', options={
            'tol': tol,
            'constr_viol_tol': tol,
            'mu_strategy': 'adaptive',
            'max_iter': 3000,
            'linear_solver': 'mumps',
            'print_level': 5
        })
    elif solverName.lower() == 'baron':
        solver = pyo.SolverFactory('baron', options={'MaxTime': 500, 'EpsA': 10**4*tol, 'AbsConFeasTol': 1*tol, 'TDo':1,'NLPSol':9, 'NumLoc':5}, executable = r'C:\baron\baron.exe')  # 'NLPSol':9, 'NumLoc':5
    return solver

#------------------------------------------------------------------------------


# Define solve statement
def solveM(m, solver):
    results = solver.solve(m, tee = True, keepfiles = False)
    return results

#------------------------------------------------------------------------------


# Define function to extract the solution from the solved m
def getSolution(m, results):
    
    # The results dictionary to store scalars
    result = {}
  
    result['memLength']                  = pyo.value(m.memLength)
    result['memWidth']                   = pyo.value(m.memWidth)
    result['memAreaCellPair']            = result['memLength']*result['memWidth'] 
    result['numCells']                   = pyo.value(m.numCells)
    result['memArea']                    = pyo.value(m.memLength*m.memWidth*m.numCells)
    result['currDens']                   = pyo.value(m.I)/(pyo.value(m.memLength)*pyo.value(m.memWidth))
    result['curr']                       = pyo.value(m.I)
    result['flowSplit']                  = pyo.value(m.flowSplit)
    result['thicknessConcentrate']       = pyo.value(m.thicknessConcentrate)
    result['thicknessDilute']            = pyo.value(m.thicknessDilute)
    result['flowInConcentrate']          = pyo.value(m.flowInConcentrate*m.numCells)*(1000*24*60*60)
    result['flowInDilute']               = pyo.value(m.flowInDilute*m.numCells)*(1000*24*60*60)
    result['concInConcentrate']          = pyo.value(m.concInConcentrate)*m.molweightN
    result['concInDilute']               = pyo.value(m.concInDilute)*m.molweightN
    result['voltCellPair']               = pyo.value(m.voltCellPair)
    result['voltTotal']                  = m.resBlank*pyo.value(m.I) +  pyo.value(m.voltCellPair*m.numCells)
    result['tonsNTotal']                 = pyo.value(m.tonsperDay[m.L.last()])*7*365
    result['kgperDay']                   = pyo.value(m.tonsperDay[m.L.last()])*1000
    result['recovery']                   = result['kgperDay']*100/(m.flowIn*(1000*24*60*60)*m.concIn*m.molweightN*(10**(-6)))
    result['capex1']                     = pyo.value(m.capex1)/ result['tonsNTotal']
    result['capex2']                     = pyo.value(m.capex2)/ result['tonsNTotal']
    result['capex']                      = result['capex1'] + result['capex2']
    result['opex1']                      = pyo.value(m.opex1)/ result['tonsNTotal']
    result['opex2']                      = pyo.value(m.opex2[m.L.last()])/ result['tonsNTotal']
    result['opex']                       = result['opex1'] + result['opex2']
    result['totalCost']                  = result['capex'] + result['opex']
    result['voltTotal']                  = pyo.value(m.voltTotal)
    result['presDrop1']                  = pyo.value(m.presDrop1[m.L.last()])/10**5
    result['presDrop2']                  = pyo.value(m.presDrop2[m.L.last()])/10**5
    result['optTotalCost']               = pyo.value(m.objective)
    result['statusVector']               = [results.solver.termination_condition]
    result['upperBound']                 = ([results.problem.upper_bound])
    result['lowerBound']                 = ([results.problem.lower_bound])
    result['totPower']                   = pyo.value(m.I)*pyo.value(m.voltTotal) + pyo.value(m.numCells)*(result['presDrop1']*pyo.value(m.flowOutConcentrateND[m.L.last()]) + result['presDrop2']*pyo.value(m.flowOutDiluteND[m.L.last()]))   # pyo.value((m.presDrop1*((m.flowOutConcentrateND*m.scaleFacFlow + m.flowInConcentrate)/2) + m.presDrop2*((m.flowOutDiluteND*m.scaleFacFlow + m.flowInDilute)/2)))
    result['SEC']                        = (pyo.value(m.I)*pyo.value(m.voltTotal) + pyo.value(m.numCells)*(result['presDrop1']*pyo.value(m.flowOutConcentrateND[m.L.last()]) + result['presDrop2']*pyo.value(m.flowOutDiluteND[m.L.last()])))*24*0.001/(result['kgperDay'])  # pyo.value((m.presDrop1*((m.flowOutConcentrateND*m.scaleFacFlow + m.flowInConcentrate)/2) + m.presDrop2*((m.flowOutDiluteND*m.scaleFacFlow + m.flowInDilute)/2))))*24*0.001/(result['kgperDay'])    
    result['massBalCheck']               = (pyo.value(m.flowOutConcentrateND[m.L.last()]) + pyo.value(m.flowOutDiluteND[m.L.last()]))*m.scaleFacFlow*pyo.value(m.numCells)*1000*24*60*60 - 192555   # units in L/day
    result['nitrBalCheck']               = (pyo.value(m.flowOutConcentrateND[m.L.last()]*m.concOutConcentrateND[m.L.last()]) + pyo.value(m.flowOutDiluteND[m.L.last()]*m.concOutDiluteND[m.L.last()]))*m.scaleFacConc*m.molweightN*1000*24*60*60*m.scaleFacFlow*pyo.value(m.numCells)/10**6 - 192555*1366/10**6    # units in kg/day

    # final value at m.L.last() plotting across runs
    try:
        result['concOutConcentrate'] = float(pyo.value(m.concOutConcentrateND[m.L.last()]))*m.scaleFacConc*m.molweightN
    except Exception:
        result['concOutConcentrate'] = None

    try:
        # osmotic flux at the outlet (units: kg/day )
        result['osmFlux'] = float(pyo.value(m.osmWaterFluxAEM[m.L.last()] + m.osmWaterFluxCEM[m.L.last()]))*pyo.value(m.numCells)*1000*24*60*60*float(pyo.value(m.memLength))*float(pyo.value(m.memWidth))
    except Exception:
        result['osmFlux'] = None

    try:
        # electroosmotic flux at the outlet (units: kg/day )
        result['eosmWaterFlux'] = float(pyo.value(m.eosmWaterFlux[m.L.last()]))*pyo.value(m.numCells)*1000*24*60*60*float(pyo.value(m.memLength))*float(pyo.value(m.memWidth))
    except Exception:
        result['eosmWaterFlux'] = None

    # Integrated totals along the channel (units: kg/day)
    try:
        # Build nondimensional length coordinates and corresponding scaled flux profiles
        L_vals = [float(pyo.value(L)) for L in m.L]
        # Osmotic water flux profile scaled to kg/day over the whole stack area
        osm_profile = [
            float(pyo.value(m.osmWaterFluxAEM[L] + m.osmWaterFluxCEM[L]))
            * pyo.value(m.numCells) * 1000 * 24 * 60 * 60 * float(pyo.value(m.memLength)) * float(pyo.value(m.memWidth))
            for L in m.L
        ]
        # Electroosmotic water flux profile scaled to kg/day over the whole stack area
        eosm_profile = [
            float(pyo.value(m.eosmWaterFlux[L]))
            * pyo.value(m.numCells) * 1000 * 24 * 60 * 60 * float(pyo.value(m.memLength)) * float(pyo.value(m.memWidth))
            for L in m.L
        ]

        # Use numpy.trapezoid over nondimensional L → totals in kg/day
        result['osmFlux_total'] = float(np.trapezoid(osm_profile, L_vals))
        result['eosmWaterFlux_total'] = float(np.trapezoid(eosm_profile, L_vals))
    except Exception:
        result['osmFlux_total'] = None
        result['eosmWaterFlux_total'] = None

    # implied inlet concentration from flux ratio (mg/L N)
    try:
        L0 = m.L.first()
        # actual model value at inlet, scaled to mg/L N
        result['concOutConcentrate_first'] = float(pyo.value(m.concOutConcentrateND[L0]))*m.scaleFacConc*m.molweightN
        # implied inlet concentration from flux ratio (mg/L N)
        num = pyo.value(m.fluxIonsTotal[L0])
        den = pyo.value(m.fluxWaterTotal[L0] + m.fluxIonsTotal[L0]*(m.molweightNH4Cl*0.001/m.densityH2O))
        result['concImplied_first'] = float(num/den*m.molweightN) if den != 0 else None
    except Exception:
        result['concOutConcentrate_first'] = None
        result['concImplied_first'] = None

    return result

def getSolutionProfiles(m, results):

    # results dictionary to store the profiles
    result2 = {}

    # physical length vector computed from m.L and memLength
    result2['L'] = [float(pyo.value(l)) * float(pyo.value(m.memLength)) for l in m.L]

    # build profile lists aligned with m.L order
    result2['concOutConcentrate']       = [float(pyo.value(m.concOutConcentrateND[L]))*m.scaleFacConc*m.molweightN for L in m.L]
    result2['concOutDilute']            = [float(pyo.value(m.concOutDiluteND[L]))     *m.scaleFacConc*m.molweightN for L in m.L]
    result2['concOutConcentrateIntCEM'] = [float(pyo.value(m.concOutConcentrateNDIntCEM[L]))*m.scaleFacConc*m.molweightN for L in m.L]
    result2['concOutDiluteIntCEM']      = [float(pyo.value(m.concOutDiluteNDIntCEM[L]))     *m.scaleFacConc*m.molweightN for L in m.L]
    result2['concOutConcentrateIntAEM'] = [float(pyo.value(m.concOutConcentrateNDIntAEM[L]))*m.scaleFacConc*m.molweightN for L in m.L]
    result2['concOutDiluteIntAEM']      = [float(pyo.value(m.concOutDiluteNDIntAEM[L]))     *m.scaleFacConc*m.molweightN for L in m.L]
    result2['flowOutConcentrate']       = [float(pyo.value(m.flowOutConcentrateND[L]))*m.scaleFacFlow*pyo.value(m.numCells)*1000*24*60*60 for L in m.L]
    result2['flowOutDilute']            = [float(pyo.value(m.flowOutDiluteND[L]))     *m.scaleFacFlow*pyo.value(m.numCells)*1000*24*60*60 for L in m.L]
    result2['moleOutConcentrate']       = [float(pyo.value(m.moleOutConcentrateND[L]))*m.scaleFacFlow*pyo.value(m.numCells)*1000*24*60*60*m.scaleFacConc*m.molweightN/10**6 for L in m.L]
    result2['moleOutDilute']            = [float(pyo.value(m.moleOutDiluteND[L]))     *m.scaleFacFlow*pyo.value(m.numCells)*1000*24*60*60*m.scaleFacConc*m.molweightN/10**6 for L in m.L]
    result2['osmFlux']                  = [float(pyo.value(m.osmWaterFluxAEM[L] + m.osmWaterFluxCEM[L]))*pyo.value(m.numCells)*1000*24*60*60*float(pyo.value(m.memLength))*float(pyo.value(m.memWidth)) for L in m.L]
    result2['eosmWaterFlux']            = [float(pyo.value(m.eosmWaterFlux[L]))*pyo.value(m.numCells)*1000*24*60*60*float(pyo.value(m.memLength))*float(pyo.value(m.memWidth)) for L in m.L]
    result2['currentDensity']          = [float(pyo.value(m.currentDensity[L])) for L in m.L]
    result2['I_profile']                = [float(pyo.value(m.I_profile[L])) for L in m.L]

    return result2