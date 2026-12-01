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
            LList = result['L']
            n = len(LList)
            for i in range(n):
                rowVals = [runIdx + 1, LList[i]]
                for key in profileKeys:
                    vals = result[key]
                    # safety: if lists are mismatched lengths, use None
                    rowVals.append(vals[i] if i < len(vals) else None)

                for col, val in enumerate(rowVals, start=1):
                    sheet[f"{get_column_letter(col)}{outRow}"] = val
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
                if isinstance(value, list) or not isinstance(value, (int, float, str)):
                    value = str(value)
                sheet[f"{get_column_letter(col)}{row}"] = value
    
    workbook.save(resultsFile)
    print(f"Results written to {resultsFile}")

