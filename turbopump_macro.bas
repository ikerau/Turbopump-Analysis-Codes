Attribute VB_Name = "TurbopumpRunner"
Option Explicit

Sub RunTurbopump()
    Dim scriptPath As String
    Dim outPath    As String
    Dim logPath    As String
    Dim wshell     As Object
    Dim exitCode   As Long

    scriptPath = ThisWorkbook.Path & "\turbopump_meanline.py"
    ' Match the extension of the running workbook (.xlsm or .xlsx)
    Dim wbExt As String
    wbExt   = "." & Split(ThisWorkbook.Name, ".")(UBound(Split(ThisWorkbook.Name, ".")))
    outPath = ThisWorkbook.Path & "\Turbo_Meanline_out" & wbExt
    logPath    = ThisWorkbook.Path & "\turbopump_run.log"

    ' Save so the script reads the latest inputs
    Application.StatusBar = "Saving inputs..."
    ThisWorkbook.Save

    ' Run script hidden, wait for it to finish
    ' Uses "py" (Windows Python Launcher). Change to "python" or a full venv path if needed.
    Application.StatusBar = "Running turbopump design  (this may take ~30 s)..."
    Set wshell = CreateObject("WScript.Shell")
    exitCode = wshell.Run( _
        "cmd /c py """ & scriptPath & """ > """ & logPath & """ 2>&1", _
        0, True)

    Application.StatusBar = False

    If exitCode <> 0 Then
        MsgBox "Script failed (exit code " & exitCode & ")." & vbCrLf & _
               "Open turbopump_run.log in this folder for details.", _
               vbCritical, "Turbopump"
        Exit Sub
    End If

    ' If the main workbook was locked, the script wrote to _out.xlsx.
    ' Copy the three result sheets back here and delete the temp file.
    If Dir(outPath) <> "" Then
        Dim wbOut As Workbook
        Application.ScreenUpdating = False
        Application.DisplayAlerts  = False
        Set wbOut = Workbooks.Open(outPath)

        Dim sheetNames As Variant
        sheetNames = Array("System", "Pump Results", "Turbine Results")
        Dim sn As Variant
        For Each sn In sheetNames
            On Error Resume Next
            ThisWorkbook.Sheets(CStr(sn)).Delete
            On Error GoTo 0
            wbOut.Sheets(CStr(sn)).Copy _
                After:=ThisWorkbook.Sheets(ThisWorkbook.Sheets.Count)
        Next sn

        wbOut.Close False
        Application.DisplayAlerts  = True
        Application.ScreenUpdating = True
        Kill outPath
    End If

    ' Jump to the System summary sheet
    On Error Resume Next
    ThisWorkbook.Sheets("System").Activate
    On Error GoTo 0

    MsgBox "Design complete. Results updated.", vbInformation, "Turbopump"
End Sub
