#------------------------------------------------------------------------------
# function:     saveResultsToExcel()                                          #
# Desctiption:  Function to save results to Excel Sheet                       #
#                                                                             #
# Input:        - results     : Results needed to print to Excel              #
#                 resultsFile : Excel file name to print the results          #
#                 SheetName   : Excel sheet name to print the results         #
#                                                                             #
# Output:       - Print to write headers and data into Excel sheet            #
#                                                                             #
#------------------------------------------------------------------------------
import openpyxl
from openpyxl.utils import get_column_letter
import numpy as np
try:
    import pyomo.environ as pyo
except Exception:  
    pyo = None

def _coerce_cell_value(val):
    """Convert values (including Pyomo/numpy types) into Excel-safe primitives."""
    if val is None:
        return None
    # Unwrap numpy scalar types
    if isinstance(val, (np.generic,)):
        try:
            return val.item()
        except Exception:
            pass
    # Try Pyomo numeric extraction if available
    if pyo is not None:
        try:
            return pyo.value(val)
        except Exception:
            pass
    # Fallback to float/int/str conversions
    if isinstance(val, (int, float, str)):
        return val
    try:
        return float(val)
    except Exception:
        return str(val)


def saveResultsToExcel(results, resultsFile, sheetName):
    
    workbook = openpyxl.Workbook()
    sheet = workbook.active
    sheet.title = sheetName
    # If the first result contains list-like profiles and a physical 'L' vector,
    # write a stacked table: columns -> run | L | <profile columns...>
    first = results[0]
    isProfileBlock = isinstance(first, dict) and 'L' in first and isinstance(first['L'], list)

    if isProfileBlock:
        # profile keys excluding 'L'
        profileKeys = [k for k in first.keys() if k != 'L']

        headers = ['run', 'L'] + profileKeys

        # write headers
        for col, header in enumerate(headers, start=1):
            sheet[f"{get_column_letter(col)}1"] = header

        # write stacked rows
        outRow = 2
        for runIdx, result in enumerate(results):
            # Coerce entire L list for safety
            LList = [
                _coerce_cell_value(x)
                for x in (result['L'] if isinstance(result['L'], list) else [result['L']])
            ]
            n = len(LList)
            for i in range(n):
                rowVals = [runIdx + 1, _coerce_cell_value(LList[i])]
                for key in profileKeys:
                    vals = result[key]
                    # safety: if lists are mismatched lengths, use None
                    cell_val = vals[i] if (isinstance(vals, list) and i < len(vals)) else None
                    rowVals.append(_coerce_cell_value(cell_val))

                for col, val in enumerate(rowVals, start=1):
                    sheet[f"{get_column_letter(col)}{outRow}"] = _coerce_cell_value(val)
                outRow += 1
    else:
        # fallback: write dicts as single-row summaries
        headers = list(first.keys())

        # Write headers
        for col, header in enumerate(headers, start=1):
            sheet[f"{get_column_letter(col)}1"] = header

        # Write data rows
        for row, result in enumerate(results, start=2):
            for col, header in enumerate(headers, start=1):
                value = result[header]
                # Convert lists to string, otherwise coerce single value
                if isinstance(value, list):
                    value = str(value)
                else:
                    value = _coerce_cell_value(value)
                sheet[f"{get_column_letter(col)}{row}"] = value
    
    workbook.save(resultsFile)
    print(f"Results written to {resultsFile}")

