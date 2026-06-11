"""
setup_macro.py — run once to create Turbo_Meanline.xlsm with an embedded
"Run Design" button that calls turbopump_meanline.py.

Requires pywin32:
    pip install pywin32

After running:
  1. Open Turbo_Meanline.xlsm and click "Enable Macros" when prompted.
  2. Click the "Run Design" button on the Inputs sheet to execute the script.
"""

import os
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
SRC  = os.path.join(SCRIPT_DIR, 'Turbo_Meanline.xlsx')
DST  = os.path.join(SCRIPT_DIR, 'Turbo_Meanline.xlsm')
BAS  = os.path.join(SCRIPT_DIR, 'turbopump_macro.bas')

if not os.path.exists(BAS):
    sys.exit(f"ERROR: turbopump_macro.bas not found at {BAS}")

# If .xlsx was deleted, recreate it from the .xlsm via openpyxl (strips VBA)
if not os.path.exists(SRC):
    if not os.path.exists(DST):
        sys.exit("ERROR: Neither Turbo_Meanline.xlsx nor Turbo_Meanline.xlsm found.")
    print("Turbo_Meanline.xlsx missing — recreating from .xlsm...")
    import openpyxl
    wb_tmp = openpyxl.load_workbook(DST, keep_vba=False)
    wb_tmp.save(SRC)
    print(f"  Saved {SRC}")

try:
    import win32com.client as win32
except ImportError:
    sys.exit(
        "ERROR: pywin32 is not installed.\n"
        "Run:  pip install pywin32\n"
        "Then re-run this script."
    )

# Delete any existing .xlsm — previous failed runs may have left duplicate
# VBA modules inside, which cause "Ambiguous name" errors on open.
if os.path.exists(DST):
    os.remove(DST)
    print("Removed old Turbo_Meanline.xlsm (will recreate cleanly).")

print(f"Opening {SRC} in Excel...")
xl = win32.gencache.EnsureDispatch('Excel.Application')
xl.Visible       = False
xl.DisplayAlerts = False

try:
    wb = xl.Workbooks.Open(SRC)

    # ── VBA module ────────────────────────────────────────────────────────────
    # Trust access to VBA project must be enabled:
    #   Excel > File > Options > Trust Center > Trust Center Settings
    #   > Macro Settings > check "Trust access to the VBA project object model"
    try:
        vbc = xl.VBE.ActiveVBProject.VBComponents

        # Fresh workbook from .xlsx has no TurbopumpRunner — just add one
        module = vbc.Add(1)          # 1 = vbext_ct_StdModule
        module.Name = 'TurbopumpRunner'

        # Read .bas file, skip the Attribute VB_Name header line
        with open(BAS, 'r') as f:
            bas_lines = f.readlines()
        code_text = ''.join(
            ln for ln in bas_lines if not ln.startswith('Attribute VB_Name'))

        module.CodeModule.AddFromString(code_text)
        print("VBA module added.")

    except Exception as e:
        xl.Quit()
        sys.exit(
            f"ERROR adding VBA module: {e}\n\n"
            "Make sure 'Trust access to the VBA project object model' is enabled:\n"
            "  Excel > File > Options > Trust Center > Trust Center Settings\n"
            "  > Macro Settings > check the box at the bottom."
        )

    # ── Button on Inputs sheet ────────────────────────────────────────────────
    ws = wb.Sheets('Inputs')

    btn = ws.Buttons().Add(5, 5, 130, 28)   # left, top, width, height in points
    btn.OnAction = 'RunTurbopump'
    btn.Caption  = 'Run Design'
    btn.Characters.Font.Bold = True
    btn.Characters.Font.Size = 11
    print("Button added to Inputs sheet.")

    # ── Save as .xlsm (FileFormat 52) ─────────────────────────────────────────
    wb.SaveAs(DST, FileFormat=52)
    wb.Close(False)
    print(f"\nDone.  Created: {DST}")
    print("Open that file in Excel and enable macros to use the Run Design button.")

except Exception as e:
    print(f"ERROR: {e}")
    raise
finally:
    xl.Quit()
