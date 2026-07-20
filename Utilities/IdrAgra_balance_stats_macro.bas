Option Explicit

Private Const GRAPH_HELPER_BASE As String = "graph helper"
Private Const GRAPH_SHEET_BASE As String = "lines graph"
Private Const CHART_TEMPLATE_PATH As String = "C:\Users\Soffi\AppData\Roaming\Microsoft\Templates\Charts\Idragrav3_stats_sheet.crtx"

' =========================
' PUBLIC: call this at the end of AddStatsSheetFromCSV_v2
' =========================
Public Sub BuildHelperAndChart(ByVal wb As Workbook, ByVal wsData As Worksheet, ByVal wsStats As Worksheet, ByVal lastRow As Long)
    ' 1) initialize custom range BEFORE helper/chart
    InitCustomPeriodFullRange wsData, wsStats, lastRow

    ' 2) helper spill
    Dim wsH As Worksheet
    Set wsH = BuildGraphHelperSheet(wb, wsData, wsStats, lastRow)

    ' force calc + wait for spill
    Application.CalculateFull
    If Not WaitForSpill(wsH.Range("A2"), 3#) Then
        ' If spill still not ready, do not crash; chart sheet will show message
        BuildLineChartSheet wb, wsStats, wsH
        Exit Sub
    End If

    Dim spill As Range
    Set spill = wsH.Range("A2").SpillRange

    ' 3) chart sheet
    BuildLineChartSheet wb, wsStats, wsH
End Sub

' =========================
' STEP 1: init B4/B5 full range
' =========================
Private Sub InitCustomPeriodFullRange(ByVal wsData As Worksheet, ByVal wsStats As Worksheet, ByVal lastRow As Long)
    Dim hdr As Variant
    hdr = wsData.Range("A2:ZZ2").Value2

    Dim colDate As Long
    colDate = FindHeaderColByCandidatesInHdr(hdr, Array("Date"))

    If colDate <= 0 Then colDate = 2

    With wsStats
        .Range("B4").Value = wsData.Cells(3, colDate).Value
        .Range("B5").Value = wsData.Cells(lastRow, colDate).Value
        .Range("B4:B5").NumberFormat = "yyyy-mm-dd"
    End With
End Sub

' =========================
' STEP 2: GRAPH HELPER
' =========================
Private Function BuildGraphHelperSheet(ByVal wb As Workbook, ByVal wsData As Worksheet, ByVal wsStats As Worksheet, ByVal lastRow As Long) As Worksheet
    Dim wsH As Worksheet
    Set wsH = AddOrReuseWorksheet(wb, GRAPH_HELPER_BASE, True) ' True = clear

    Dim hdr As Variant
    hdr = wsData.Range("A2:ZZ2").Value2

    Dim colDate As Long, colPond As Long, colIrr As Long, colRain As Long
    Dim thetaCols() As Long

    colDate = FindHeaderColByCandidatesInHdr(hdr, Array("Date"))
    colPond = FindHeaderColByCandidatesInHdr(hdr, Array("pond height (mm)", "pond height"))
    colIrr = FindHeaderColByCandidatesInHdr(hdr, Array("irrigation (mm)", "irrigation"))
    colRain = FindHeaderColByCandidatesInHdr(hdr, Array("rain (mm)", "rain"))
    thetaCols = FindColsByPrefix(hdr, "Theta")

    If colDate <= 0 Then colDate = 2
    If colPond <= 0 Then colPond = 3
    If colIrr <= 0 Then colIrr = 4
    If colRain <= 0 Then colRain = 5

    Dim thetaCount As Long, helperColCount As Long
    If HasAny(thetaCols) Then
        thetaCount = UBound(thetaCols) - LBound(thetaCols) + 1
    Else
        thetaCount = 0
    End If
    helperColCount = 4 + thetaCount

    ' headers
    Dim arr() As Variant
    ReDim arr(1 To 1, 1 To helperColCount)

    arr(1, 1) = "Date"
    arr(1, 2) = "pond height (mm)"
    arr(1, 3) = "irrigation (mm)"
    arr(1, 4) = "rain (mm)"

    Dim k As Long
    For k = 1 To thetaCount
        arr(1, 4 + k) = "Theta" & k
    Next k

    wsH.Range("A1").Resize(1, helperColCount).Value = arr

    ' spill formula in A2
    Dim f As String
    f = GraphHelperFormula2Local(wsData.Name, wsStats.Name, lastRow, colDate, colPond, colIrr, colRain, thetaCols)

    wsH.Range("A2").Formula2Local = f

    ' Excel sometimes injects implicit intersection =@ ... remove if it happens
    If Left$(wsH.Range("A2").Formula2Local, 2) = "=@" Then
        wsH.Range("A2").Formula2Local = Mid$(wsH.Range("A2").Formula2Local, 2)
    End If

    ' formats
    Dim lastHelperColLetter As String
    lastHelperColLetter = ColLetter(helperColCount)

    wsH.Columns("A").NumberFormat = "yyyy-mm-dd"
    wsH.Columns("A:" & lastHelperColLetter).ColumnWidth = 14
    wsH.Columns("A").ColumnWidth = 12

    Set BuildGraphHelperSheet = wsH
End Function

Private Function GraphHelperFormula2Local(ByVal dataName As String, ByVal statsSheetName As String, ByVal lastRow As Long, _
                                          ByVal colDate As Long, ByVal colPond As Long, ByVal colIrr As Long, ByVal colRain As Long, _
                                          ByRef thetaCols() As Long) As String
    Dim parts As String
    parts = SheetRangeRef(dataName, colDate, 3, lastRow) & ";" & _
            SheetRangeRef(dataName, colPond, 3, lastRow) & ";" & _
            SheetRangeRef(dataName, colIrr, 3, lastRow) & ";" & _
            SheetRangeRef(dataName, colRain, 3, lastRow)

    Dim k As Long
    If HasAny(thetaCols) Then
        For k = LBound(thetaCols) To UBound(thetaCols)
            parts = parts & ";" & SheetRangeRef(dataName, thetaCols(k), 3, lastRow)
        Next k
    End If

    Dim dateRef As String
    dateRef = SheetRangeRef(dataName, colDate, 3, lastRow)

    GraphHelperFormula2Local = _
        "=SE.ERRORE(" & _
            "FILTRO(" & _
                "STACK.ORIZ(" & parts & ");" & _
                "(" & dateRef & ">='" & statsSheetName & "'!$B$4)*" & _
                "(" & dateRef & "<='" & statsSheetName & "'!$B$5)" & _
            ");" & _
            """""" & _
        ")"
End Function

' Wait for A2# to exist
Private Function WaitForSpill(ByVal topLeft As Range, ByVal secondsMax As Double) As Boolean
    Dim t As Double: t = Timer
    Do
        DoEvents
        topLeft.Parent.Calculate
        Application.Calculate

        If HasSpill(topLeft) Then
            WaitForSpill = True
            Exit Function
        End If
    Loop While (Timer - t) < secondsMax

    WaitForSpill = False
End Function

Private Function HasSpill(ByVal topLeft As Range) As Boolean
    On Error GoTo nope
    Dim r As Range
    Set r = topLeft.SpillRange
    HasSpill = Not r Is Nothing
    Exit Function
nope:
    HasSpill = False
End Function

' =========================
' STEP 3: CHART SHEET (no cells) - bind to helper range via SetSourceData
' =========================
Private Sub BuildLineChartSheet(ByVal wb As Workbook, ByVal wsStats As Worksheet, ByVal wsH As Worksheet)

    Dim ch As Chart
    Set ch = AddOrReuseChartSheet(wb, GRAPH_SHEET_BASE)

    ' Make sure helper is calculated
    Application.CalculateFull
    wsH.Calculate

    ' Find last row with data in helper col A (Date)
    Dim lastR As Long
    lastR = wsH.Cells(wsH.Rows.Count, "A").End(xlUp).Row

    ' Need at least header + 1 data row
    If lastR < 2 Then
        ch.ChartArea.Clear
        ch.HasTitle = True
        ch.ChartTitle.Text = "NO DATA: helper has no rows yet"
        Exit Sub
    End If

    Dim lastC As Long
    lastC = wsH.Cells(1, wsH.Columns.Count).End(xlToLeft).Column
    If lastC < 2 Then lastC = 2

    ' Source range
    Dim src As Range
    Set src = wsH.Range(wsH.Cells(1, 1), wsH.Cells(lastR, lastC))

    Dim xRng As Range
    Set xRng = wsH.Range(wsH.Cells(2, 1), wsH.Cells(lastR, 1))

    ' HARD reset the chart
    ch.ChartArea.Clear

    ' 1) Bind data first
    ch.SetSourceData Source:=src, PlotBy:=xlColumns

    ' Force dates as X axis
    On Error Resume Next
    ch.Axes(xlCategory).CategoryNames = xRng
    On Error GoTo 0

    ' 2) Apply template AFTER data
    If Dir$(CHART_TEMPLATE_PATH) <> vbNullString Then
        On Error Resume Next
        ch.ApplyChartTemplate CHART_TEMPLATE_PATH
        On Error GoTo 0

        ' 3) Re-bind AGAIN because some templates wipe or re-orient series
        ch.SetSourceData Source:=src, PlotBy:=xlColumns
        On Error Resume Next
        ch.Axes(xlCategory).CategoryNames = xRng
        On Error GoTo 0
    End If

    ' Axis titles
    On Error Resume Next
    ch.Axes(xlValue, xlPrimary).HasTitle = True
    ch.Axes(xlValue, xlPrimary).AxisTitle.Text = "Theta [-]"
    ch.Axes(xlValue, xlSecondary).HasTitle = True
    ch.Axes(xlValue, xlSecondary).AxisTitle.Text = "Water amount [mm]"
    On Error GoTo 0

    ' Title (safe)
    ch.HasTitle = True
    ch.ChartTitle.Text = "Custom period (" & _
        Format$(wsStats.Range("B4").Value, "yyyy-mm-dd") & " to " & _
        Format$(wsStats.Range("B5").Value, "yyyy-mm-dd") & ")"

    ch.HasTitle = False

End Sub

' =========================
' WORKSHEET / CHARTSHEET helpers
' =========================
Private Function AddOrReuseWorksheet(ByVal wb As Workbook, ByVal baseName As String, ByVal clearContents As Boolean) As Worksheet
    Dim ws As Worksheet
    For Each ws In wb.Worksheets
        If LCase$(ws.Name) = LCase$(baseName) Then
            If clearContents Then ws.Cells.Clear
            Set AddOrReuseWorksheet = ws
            Exit Function
        End If
    Next ws

    Set ws = wb.Worksheets.Add(After:=wb.Worksheets(wb.Worksheets.Count))
    ws.Name = baseName
    If clearContents Then ws.Cells.Clear
    Set AddOrReuseWorksheet = ws
End Function

Private Function AddOrReuseChartSheet(ByVal wb As Workbook, ByVal baseName As String) As Chart
    Dim ch As Chart
    For Each ch In wb.Charts
        If LCase$(ch.Name) = LCase$(baseName) Then
            Set AddOrReuseChartSheet = ch
            Exit Function
        End If
    Next ch

    Set ch = wb.Charts.Add(After:=wb.Worksheets(wb.Worksheets.Count))
    ch.Name = baseName
    Set AddOrReuseChartSheet = ch
End Function

' Custom-period formulas (E8:E17)
' =========================
Private Sub FillCustomPeriodFormulas(ByVal wsStats As Worksheet, ByVal wsData As Worksheet, ByVal dataName As String, ByVal lastRow As Long)
    Dim hdr As Variant
    hdr = wsData.Range("A2:ZZ2").Value2

    Dim colDate As Long, colPond As Long, colIrr As Long, colRain As Long
    Dim colInterception As Long, colRunoff As Long, colInfiltration As Long, colEvaporation As Long
    Dim colPreferentialBottom As Long
    Dim percCols() As Long, tranCols() As Long, wcontCols() As Long, preferentialReceivedCols() As Long

    ResolveSourceColumns wsData, hdr, colDate, colPond, colIrr, colRain, colInterception, colRunoff, colInfiltration, colEvaporation, colPreferentialBottom, percCols, tranCols, wcontCols, preferentialReceivedCols

    ' Single-column custom totals (SUMIFS)
    wsStats.Range("E8").Formula2Local = SumIfsLocalByCol(dataName, colRain, colDate, lastRow)         ' Rain
    wsStats.Range("E9").Formula2Local = SumIfsLocalByCol(dataName, colIrr, colDate, lastRow)          ' Irrigation
    wsStats.Range("E10").Formula2Local = SumIfsLocalByCol(dataName, colInterception, colDate, lastRow) ' Interception
    wsStats.Range("E11").Formula2Local = SumIfsLocalByCol(dataName, colRunoff, colDate, lastRow)      ' Runoff
    wsStats.Range("E12").Formula2Local = TotalInfiltrationIfsLocal(dataName, colInfiltration, colDate, preferentialReceivedCols, lastRow) ' Matrix + preferential infiltration received by layers
    wsStats.Range("E15").Formula2Local = SumIfsLocalByCol(dataName, colEvaporation, colDate, lastRow) ' Evaporation

    ' Gw recharge = deepest matrix Perc.* + preferential bottom flow -> row 13
    wsStats.Range("E13").Formula2Local = RechargeIfsLocal(dataName, RightMostCol(percCols), colPreferentialBottom, colDate, lastRow)

    ' Transpiration = sum all Tran.* columns -> row 14
    wsStats.Range("E14").Formula2Local = SumIfsAcrossColsLocal(dataName, colDate, tranCols, lastRow)

    ' Soil storage change (sum of Wcont.*) within range -> row 16
    wsStats.Range("E16").Formula2Local = StorageChangeAcrossColsLocal(dataName, colDate, wcontCols, lastRow)

    ' Pond storage change within range (pond height column) -> row 17
    wsStats.Range("E17").Formula2Local = PondChangeLocal(dataName, colDate, colPond, lastRow)

    wsStats.Range("E8:E17").NumberFormat = "0.0000"
End Sub

' --- SUMIFS for one column in the custom date window (B4:B5 on stats sheet) ---
Private Function SumIfsLocalByCol(ByVal dataName As String, ByVal valueCol As Long, ByVal dateCol As Long, ByVal lastRow As Long) As String
    If valueCol <= 0 Or dateCol <= 0 Then
        SumIfsLocalByCol = "=0"
        Exit Function
    End If

    SumIfsLocalByCol = "=SOMMA.PIÙ.SE('" & dataName & "'!" & ColLetter(valueCol) & "3:" & ColLetter(valueCol) & lastRow & _
                        ";'" & dataName & "'!" & ColLetter(dateCol) & "3:" & ColLetter(dateCol) & lastRow & "; "">=""&$B$4" & _
                        ";'" & dataName & "'!" & ColLetter(dateCol) & "3:" & ColLetter(dateCol) & lastRow & "; ""<=""&$B$5)"
End Function

' Matrix infiltration remains a single source column; preferential infiltration is
' the sum of water actually deposited into all receiving soil layers.
Private Function TotalInfiltrationIfsLocal(ByVal dataName As String, ByVal matrixCol As Long, ByVal dateCol As Long, ByRef preferentialCols() As Long, ByVal lastRow As Long) As String
    TotalInfiltrationIfsLocal = SumIfsLocalByCol(dataName, matrixCol, dateCol, lastRow) & "+" & _
                                    Mid$(SumIfsAcrossColsLocal(dataName, dateCol, preferentialCols, lastRow), 2)
End Function

' Groundwater recharge combines matrix drainage at the deepest interface with
' preferential water routed directly or by overflow below the simulated profile.
Private Function RechargeIfsLocal(ByVal dataName As String, ByVal matrixCol As Long, ByVal preferentialBottomCol As Long, ByVal dateCol As Long, ByVal lastRow As Long) As String
    RechargeIfsLocal = SumIfsLocalByCol(dataName, matrixCol, dateCol, lastRow) & "+" & _
                            Mid$(SumIfsLocalByCol(dataName, preferentialBottomCol, dateCol, lastRow), 2)
End Function

Private Function SumAllRowsLocalByCol(ByVal dataName As String, ByVal valueCol As Long, ByVal lastRow As Long) As String
    If valueCol <= 0 Then
        SumAllRowsLocalByCol = "=0"
    Else
        SumAllRowsLocalByCol = "=SOMMA('" & dataName & "'!" & ColLetter(valueCol) & "3:" & ColLetter(valueCol) & lastRow & ")"
    End If
End Function

Private Function SumAllRowsAcrossColsLocal(ByVal dataName As String, ByRef cols() As Long, ByVal lastRow As Long) As String
    If Not HasAny(cols) Then
        SumAllRowsAcrossColsLocal = "=0"
        Exit Function
    End If

    Dim k As Long, f As String
    f = "="
    For k = LBound(cols) To UBound(cols)
        If k > LBound(cols) Then f = f & "+"
        f = f & "SOMMA('" & dataName & "'!" & ColLetter(cols(k)) & "3:" & ColLetter(cols(k)) & lastRow & ")"
    Next k
    SumAllRowsAcrossColsLocal = f
End Function

Private Function TotalInfiltrationAllRowsLocal(ByVal dataName As String, ByVal matrixCol As Long, ByRef preferentialCols() As Long, ByVal lastRow As Long) As String
    TotalInfiltrationAllRowsLocal = SumAllRowsLocalByCol(dataName, matrixCol, lastRow) & "+" & _
                                        Mid$(SumAllRowsAcrossColsLocal(dataName, preferentialCols, lastRow), 2)
End Function

' --- SUMIFS over multiple columns: SUM(SUMIFS(col1), SUMIFS(col2), ...) ---
Private Function SumIfsAcrossColsLocal(ByVal dataName As String, ByVal dateCol As Long, ByRef cols() As Long, ByVal lastRow As Long) As String
    If Not HasAny(cols) Or dateCol <= 0 Then
        SumIfsAcrossColsLocal = "=0"
        Exit Function
    End If

    Dim k As Long, f As String
    f = "="
    For k = LBound(cols) To UBound(cols)
        If k > LBound(cols) Then f = f & "+"
        f = f & "SOMMA.PIÙ.SE('" & dataName & "'!" & ColLetter(cols(k)) & "3:" & ColLetter(cols(k)) & lastRow & _
                ";'" & dataName & "'!" & ColLetter(dateCol) & "3:" & ColLetter(dateCol) & lastRow & "; "">=""&$B$4" & _
                ";'" & dataName & "'!" & ColLetter(dateCol) & "3:" & ColLetter(dateCol) & lastRow & "; ""<=""&$B$5)"
    Next k

    SumIfsAcrossColsLocal = f
End Function

' --- Storage change across Wcont.* columns within the custom window ---
' Uses LET+FILTRO to get first and last value inside the date window, per column, then sums them.
Private Function StorageChangeAcrossColsLocal(ByVal dataName As String, ByVal dateCol As Long, ByRef cols() As Long, ByVal lastRow As Long) As String
    If Not HasAny(cols) Or dateCol <= 0 Then
        StorageChangeAcrossColsLocal = "=0"
        Exit Function
    End If

    Dim k As Long, part As String, f As String
    f = "="

    For k = LBound(cols) To UBound(cols)
        If k > LBound(cols) Then f = f & "+"

        part = _
            "LET(" & _
            "d;'" & dataName & "'!" & ColLetter(dateCol) & "3:" & ColLetter(dateCol) & lastRow & ";" & _
            "s0;SE(CONTA.SE(d;$B$4-1)>0;$B$4-1;$B$4);" & _
            "x;'" & dataName & "'!" & ColLetter(cols(k)) & "3:" & ColLetter(cols(k)) & lastRow & ";" & _
            "xf;FILTRO(x;(d>=s0)*(d<=$B$5));" & _
            "SE.ERRORE(INDICE(xf;RIGHE(xf))-INDICE(xf;1);0)" & _
            ")"

        f = f & part
    Next k

    StorageChangeAcrossColsLocal = f
End Function

' --- Pond change within custom window ---
Private Function PondChangeLocal(ByVal dataName As String, ByVal dateCol As Long, ByVal pondCol As Long, ByVal lastRow As Long) As String
    If dateCol <= 0 Or pondCol <= 0 Then
        PondChangeLocal = "=0"
        Exit Function
    End If

    PondChangeLocal = _
        "=LET(" & _
        "d;'" & dataName & "'!" & ColLetter(dateCol) & "3:" & ColLetter(dateCol) & lastRow & ";" & _
        "s0;SE(CONTA.SE(d;$B$4-1)>0;$B$4-1;$B$4);" & _
        "x;'" & dataName & "'!" & ColLetter(pondCol) & "3:" & ColLetter(pondCol) & lastRow & ";" & _
        "xf;FILTRO(x;(d>=s0)*(d<=$B$5));" & _
        "SE.ERRORE(INDICE(xf;RIGHE(xf))-INDICE(xf;1);0)" & _
        ")"
End Function

' =========================
' Small helpers needed here
' =========================
Private Function HasAny(ByRef cols() As Long) As Boolean
    On Error GoTo no
    HasAny = (LBound(cols) <= UBound(cols)) And (cols(LBound(cols)) <> 0)
    Exit Function
no:
    HasAny = False
End Function

Private Function ColLetter(ByVal colNum As Long) As String
    If colNum <= 0 Then
        ColLetter = "A"
    Else
        ColLetter = Split(Cells(1, colNum).Address(True, False), "$")(0)
    End If
End Function

Private Function SheetRangeRef(ByVal sheetName As String, ByVal colNum As Long, ByVal row1 As Long, ByVal row2 As Long) As String
    SheetRangeRef = "'" & sheetName & "'!$" & ColLetter(colNum) & "$" & row1 & ":$" & ColLetter(colNum) & "$" & row2
End Function

Private Function SeasonAvg_MatrixLocal(ByVal dataName As String, ByVal dateCol As Long, ByVal valueCol As Long, ByVal lastRow As Long) As String
    If dateCol <= 0 Or valueCol <= 0 Then
        SeasonAvg_MatrixLocal = "=0"
        Exit Function
    End If

    SeasonAvg_MatrixLocal = _
        "=LET(" & _
        "d;'" & dataName & "'!" & ColLetter(dateCol) & "3:" & ColLetter(dateCol) & lastRow & ";" & _
        "x;'" & dataName & "'!" & ColLetter(valueCol) & "3:" & ColLetter(valueCol) & lastRow & ";" & _
        "s;FILTRO($I$2:$I$200;$I$2:$I$200<>"""");" & _
        "e;FILTRO($J$2:$J$200;$J$2:$J$200<>"""");" & _
        "m;RIGHE(s);" & _
        "SE(m=0;"""";" & _
            "LET(" & _
            "mask;(d>=MATR.TRASPOSTA(s))*(d<=MATR.TRASPOSTA(e));" & _
            "tot;MATR.PRODOTTO(MATR.TRASPOSTA(x);mask);" & _
            "MEDIA(tot)" & _
            ")" & _
        ")" & _
        ")"
End Function

Private Function SeasonAvg_AcrossCols_MatrixLocal(ByVal dataName As String, ByVal dateCol As Long, ByRef cols() As Long, ByVal lastRow As Long) As String
    If Not HasAny(cols) Or dateCol <= 0 Then
        SeasonAvg_AcrossCols_MatrixLocal = "=0"
        Exit Function
    End If

    Dim k As Long
    Dim xExpr As String
    xExpr = "'" & dataName & "'!" & ColLetter(cols(LBound(cols))) & "3:" & ColLetter(cols(LBound(cols))) & lastRow

    For k = LBound(cols) + 1 To UBound(cols)
        xExpr = xExpr & "+'" & dataName & "'!" & ColLetter(cols(k)) & "3:" & ColLetter(cols(k)) & lastRow
    Next k

    SeasonAvg_AcrossCols_MatrixLocal = _
        "=LET(" & _
        "d;'" & dataName & "'!" & ColLetter(dateCol) & "3:" & ColLetter(dateCol) & lastRow & ";" & _
        "x;" & xExpr & ";" & _
        "s;FILTRO($I$2:$I$200;$I$2:$I$200<>"""");" & _
        "e;FILTRO($J$2:$J$200;$J$2:$J$200<>"""");" & _
        "m;RIGHE(s);" & _
        "SE(m=0;"""";" & _
            "LET(" & _
            "mask;(d>=MATR.TRASPOSTA(s))*(d<=MATR.TRASPOSTA(e));" & _
            "tot;MATR.PRODOTTO(MATR.TRASPOSTA(x);mask);" & _
            "MEDIA(tot)" & _
            ")" & _
        ")" & _
        ")"
End Function

Private Function TotalInfiltrationSeasonAvgLocal(ByVal dataName As String, ByVal dateCol As Long, ByVal matrixCol As Long, ByRef preferentialCols() As Long, ByVal lastRow As Long) As String
    TotalInfiltrationSeasonAvgLocal = SeasonAvg_MatrixLocal(dataName, dateCol, matrixCol, lastRow) & "+" & _
                                            Mid$(SeasonAvg_AcrossCols_MatrixLocal(dataName, dateCol, preferentialCols, lastRow), 2)
End Function

Private Function RechargeSeasonAvgLocal(ByVal dataName As String, ByVal dateCol As Long, ByVal matrixCol As Long, ByVal preferentialBottomCol As Long, ByVal lastRow As Long) As String
    RechargeSeasonAvgLocal = SeasonAvg_MatrixLocal(dataName, dateCol, matrixCol, lastRow) & "+" & _
                                Mid$(SeasonAvg_MatrixLocal(dataName, dateCol, preferentialBottomCol, lastRow), 2)
End Function

Private Function SheetExists(ByVal wb As Workbook, ByVal sheetName As String) As Boolean
    On Error Resume Next
    SheetExists = Not wb.Worksheets(sheetName) Is Nothing
    On Error GoTo 0
End Function


' ----------------------------
' Import matching parameters_ID.csv from the source workbook directory
' Example: balance_255.csv -> parameters_255.csv
' ----------------------------
Private Sub ImportMatchingParametersFile(ByVal targetWb As Workbook, ByVal wsData As Worksheet)
    Dim sourceFolder As String
    sourceFolder = targetWb.Path

    ' A matching adjacent file cannot be resolved until the balance workbook has a path.
    If Len(sourceFolder) = 0 Then
        MsgBox "The parameters file could not be imported because the balance workbook has not been saved yet.", _
               vbInformation, "Parameters import"
        Exit Sub
    End If

    Dim numericID As String
    numericID = ExtractLastNumericID(targetWb.Name)

    If Len(numericID) = 0 Then
        MsgBox "No numerical ID was found in the balance filename '" & targetWb.Name & "'." & vbCrLf & _
               "The parameters file was not imported.", vbInformation, "Parameters import"
        Exit Sub
    End If

    Dim parametersFileName As String
    Dim parametersPath As String
    parametersFileName = "parameters_" & numericID & ".csv"
    parametersPath = sourceFolder & Application.PathSeparator & parametersFileName

    If Len(Dir$(parametersPath, vbNormal)) = 0 Then
        MsgBox "The matching parameters file was not found:" & vbCrLf & parametersPath, _
               vbInformation, "Parameters import"
        Exit Sub
    End If

    Dim sourceWb As Workbook
    Dim sourceWs As Worksheet
    Dim targetWs As Worksheet
    Dim targetSheetName As String
    Dim previousAlerts As Boolean

    On Error GoTo importFail

    previousAlerts = Application.DisplayAlerts
    Application.DisplayAlerts = False

    ' Open explicitly as a semicolon-delimited file, independently of the user's
    ' current Excel delimiter settings.
    Workbooks.OpenText _
        Filename:=parametersPath, _
        Origin:=xlWindows, _
        StartRow:=1, _
        DataType:=xlDelimited, _
        TextQualifier:=xlTextQualifierDoubleQuote, _
        ConsecutiveDelimiter:=False, _
        Tab:=False, _
        Semicolon:=True, _
        Comma:=False, _
        Space:=False, _
        Other:=False, _
        Local:=True

    Set sourceWb = ActiveWorkbook
    Set sourceWs = sourceWb.Worksheets(1)

    targetSheetName = Left$("parameters_" & numericID, 31)
    Set targetWs = AddOrReuseWorksheet(targetWb, targetSheetName, True)

    sourceWs.UsedRange.Copy Destination:=targetWs.Range("A1")
    targetWs.UsedRange.Columns.AutoFit

    sourceWb.Close SaveChanges:=False
    Set sourceWb = Nothing

    Application.DisplayAlerts = previousAlerts
    wsData.Activate
    Exit Sub

importFail:
    Dim importError As String
    importError = Err.Description

    On Error Resume Next
    If Not sourceWb Is Nothing Then sourceWb.Close SaveChanges:=False
    Application.DisplayAlerts = previousAlerts
    wsData.Activate
    On Error GoTo 0

    MsgBox "The matching parameters file was found but could not be imported." & vbCrLf & _
           parametersPath & vbCrLf & vbCrLf & importError, _
           vbExclamation, "Parameters import"
End Sub

Private Function ExtractLastNumericID(ByVal fileName As String) As String
    Dim baseName As String
    Dim dotPos As Long
    Dim i As Long, endPos As Long

    baseName = fileName
    dotPos = InStrRev(baseName, ".")
    If dotPos > 1 Then baseName = Left$(baseName, dotPos - 1)

    ' Find the final digit in the base filename.
    For i = Len(baseName) To 1 Step -1
        If Mid$(baseName, i, 1) Like "#" Then
            endPos = i
            Exit For
        End If
    Next i

    If endPos = 0 Then Exit Function

    ' Continue backwards to the start of that final contiguous digit group.
    i = endPos
    Do While i > 1 And Mid$(baseName, i - 1, 1) Like "#"
        i = i - 1
    Loop

    ExtractLastNumericID = Mid$(baseName, i, endPos - i + 1)
End Function

' ========= PUBLIC ENTRY =========
Public Sub AddStatsSheetFromCSV_v2()
    Dim wb As Workbook
    Dim wsData As Worksheet, wsStats As Worksheet
    Dim dataName As String, statsName As String, baseName As String
    Dim i As Long, lastRow As Long
    Dim prevCalc As XlCalculation
    Dim prevScreenUpdating As Boolean

    Set wb = ActiveWorkbook
    Set wsData = ActiveSheet

    lastRow = GetLastDataRow(wsData)
    If lastRow < 3 Then Exit Sub

    prevScreenUpdating = Application.ScreenUpdating
    prevCalc = Application.Calculation

    Application.ScreenUpdating = False
    Application.Calculation = xlCalculationManual

    On Error GoTo cleanFail

    NormalizeIdrAgraCsvDatesOnly wsData
    MakeLeadingDuplicateDatesUnique wsData
    lastRow = GetLastDataRow(wsData)
    dataName = wsData.Name

    ' Import the adjacent parameters_ID.csv into this workbook for reference.
    ImportMatchingParametersFile wb, wsData

    ' unique stats sheet name
    baseName = "See stats here"
    statsName = baseName
    i = 1
    Do While SheetExists(wb, statsName)
        i = i + 1
        statsName = baseName & "_" & i
    Loop

    Set wsStats = wb.Worksheets.Add(After:=wb.Worksheets(wb.Worksheets.Count))
    wsStats.Name = statsName
    wsStats.Cells.Clear

    SetupStatsLayout wsStats, wsData, lastRow
    FillTotalsAndDerived wsStats, wsData, dataName, lastRow

    ' year table + buttons
    BuildYearTableAndButtons wsStats, wsData, lastRow

    ' build helper + chart sheets (based on custom period B4:B5)
    Application.Calculation = xlCalculationAutomatic
    Application.CalculateFull

    BuildHelperAndChart wb, wsData, wsStats, lastRow

    ' make B:E same width
    Dim w As Double
    w = wsStats.Columns("B").ColumnWidth
    wsStats.Columns("B:E").ColumnWidth = w

    FreezeSourceSheetHeaders wsData

cleanExit:
    Application.Calculation = prevCalc
    Application.ScreenUpdating = prevScreenUpdating
    Exit Sub

cleanFail:
    Application.Calculation = prevCalc
    Application.ScreenUpdating = prevScreenUpdating
    Err.Raise Err.Number, Err.Source, Err.Description
End Sub

Private Function SeasonAvg_PondChangeLocal(ByVal dataName As String, ByVal dateCol As Long, ByVal pondCol As Long, ByVal lastRow As Long) As String
    If dateCol <= 0 Or pondCol <= 0 Then
        SeasonAvg_PondChangeLocal = "=0"
        Exit Function
    End If

    SeasonAvg_PondChangeLocal = _
        "=LET(" & _
        "d;'" & dataName & "'!" & ColLetter(dateCol) & "3:" & ColLetter(dateCol) & lastRow & ";" & _
        "p;'" & dataName & "'!" & ColLetter(pondCol) & "3:" & ColLetter(pondCol) & lastRow & ";" & _
        "s;FILTRO($I$2:$I$200;$I$2:$I$200<>"""");" & _
        "e;FILTRO($J$2:$J$200;$J$2:$J$200<>"""");" & _
        "n;RIGHE(s);" & _
        "SE(n=0;"""";" & _
        "MEDIA(MAP(SEQUENZA(n);LAMBDA(i;" & _
        "LET(si;INDICE(s;i);ei;INDICE(e;i);s0;SE(CONTA.SE(d;si-1)>0;si-1;si);pf;FILTRO(p;(d>=s0)*(d<=ei));" & _
        "SE.ERRORE(INDICE(pf;RIGHE(pf))-INDICE(pf;1);0)" & _
        "))))" & _
        ")" & _
        ")"
End Function

Private Function SeasonAvg_StorageChangeAcrossColsLocal(ByVal dataName As String, ByVal dateCol As Long, ByRef cols() As Long, ByVal lastRow As Long) As String
    If Not HasAny(cols) Or dateCol <= 0 Then
        SeasonAvg_StorageChangeAcrossColsLocal = "=0"
        Exit Function
    End If

    Dim k As Long, f As String
    f = "=LET(" & _
        "d;'" & dataName & "'!" & ColLetter(dateCol) & "3:" & ColLetter(dateCol) & lastRow & ";" & _
        "s;FILTRO($I$2:$I$200;$I$2:$I$200<>"""");" & _
        "e;FILTRO($J$2:$J$200;$J$2:$J$200<>"""");" & _
        "n;RIGHE(s);" & _
        "SE(n=0;"""";" & _
        "MEDIA(MAP(SEQUENZA(n);LAMBDA(i;("

    For k = LBound(cols) To UBound(cols)
        If k > LBound(cols) Then f = f & "+"

        f = f & _
            "LET(si;INDICE(s;i);ei;INDICE(e;i);s0;SE(CONTA.SE(d;si-1)>0;si-1;si);" & _
            "x;'" & dataName & "'!" & ColLetter(cols(k)) & "3:" & ColLetter(cols(k)) & lastRow & ";" & _
            "xf;FILTRO(x;(d>=s0)*(d<=ei));" & _
            "SE.ERRORE(INDICE(xf;RIGHE(xf))-INDICE(xf;1);0)" & _
            ")"
    Next k

    f = f & "))))))" & _
        ")"

    SeasonAvg_StorageChangeAcrossColsLocal = f
End Function

Private Function SeasonAvg_SumifsAcrossColsLocal(ByVal dataName As String, ByVal dateCol As Long, ByRef cols() As Long, ByVal lastRow As Long) As String
    If Not HasAny(cols) Or dateCol <= 0 Then
        SeasonAvg_SumifsAcrossColsLocal = "=0"
        Exit Function
    End If

    Dim f As String, k As Long
    f = "=LET(" & _
        "d;'" & dataName & "'!" & ColLetter(dateCol) & "3:" & ColLetter(dateCol) & lastRow & ";" & _
        "s;FILTRO($I$2:$I$200;$I$2:$I$200<>"""");" & _
        "e;FILTRO($J$2:$J$200;$J$2:$J$200<>"""");" & _
        "n;RIGHE(s);" & _
        "SE(n=0;"""";" & _
        "MEDIA(MAP(SEQUENZA(n);LAMBDA(i;"

    ' build: SUMIFS(col1)+SUMIFS(col2)+...
    For k = LBound(cols) To UBound(cols)
        If k > LBound(cols) Then f = f & "+"
        f = f & "SOMMA.PIÙ.SE('" & dataName & "'!" & ColLetter(cols(k)) & "3:" & ColLetter(cols(k)) & lastRow & _
                ";d;"">=""&INDICE(s;i);d;""<=""&INDICE(e;i))"
    Next k

    f = f & "))) ))" & _
        ")"

    SeasonAvg_SumifsAcrossColsLocal = f
End Function

' Build: (last-first) inside ONE season row (Irow:Jrow), summed over all Wcont.* columns
Private Function OneSeason_StorageChangeAcrossColsLocal(ByVal dataName As String, ByVal dateCol As Long, ByRef wcontCols() As Long, ByVal lastRow As Long, ByVal seasonRow As Long) As String
    If Not HasAny(wcontCols) Or dateCol <= 0 Then
        OneSeason_StorageChangeAcrossColsLocal = "=0"
        Exit Function
    End If

    Dim k As Long, f As String
    f = "=LET(" & _
        "d;'" & dataName & "'!" & ColLetter(dateCol) & "3:" & ColLetter(dateCol) & lastRow & ";" & _
        "s;$I$" & seasonRow & ";" & _
        "e;$J$" & seasonRow & ";" & _
        "s0;SE(CONTA.SE(d;s-1)>0;s-1;s);"

    ' sum of deltas over columns
    f = f & " ("

    For k = LBound(wcontCols) To UBound(wcontCols)
        If k > LBound(wcontCols) Then f = f & "+"

        f = f & _
            "LET(x;'" & dataName & "'!" & ColLetter(wcontCols(k)) & "3:" & ColLetter(wcontCols(k)) & lastRow & ";" & _
            "xf;FILTRO(x;(d>=s0)*(d<=e));" & _
            "SE.ERRORE(INDICE(xf;RIGHE(xf))-INDICE(xf;1);0)" & _
            ")"
    Next k

    f = f & " )" & _
        ")"

    OneSeason_StorageChangeAcrossColsLocal = f
End Function

' Writes helper formulas in L2:L200 and sets D16 to their average
Private Sub SetupSeasonStorageHelpers(ByVal wsStats As Worksheet, ByVal dataName As String, ByVal dateCol As Long, ByRef wcontCols() As Long, ByVal lastRow As Long)

    Dim r As Long
    ' header (optional)
    wsStats.Range("L1").Value = "Season soil storage change"

    ' Fill helpers for each season row that has I/J
    For r = 2 To 200
        wsStats.Cells(r, "L").Formula2Local = _
            "=SE( O($I$" & r & "=""""; $J$" & r & "=""""); """"; " & _
            Mid$(OneSeason_StorageChangeAcrossColsLocal(dataName, dateCol, wcontCols, lastRow, r), 2) & _
            ")"
    Next r

    ' D16 = average of helper values
    wsStats.Range("D16").Formula2Local = _
        "=SE.ERRORE(MEDIA(FILTRO($L$2:$L$200;$L$2:$L$200<>""""));0)"

    ' (optional) hide helper column
    wsStats.Columns("L").Hidden = True
End Sub

' ----------------------------
' Layout
' ----------------------------
Private Sub SetupStatsLayout(ByVal ws As Worksheet, ByVal wsData As Worksheet, ByVal lastRow As Long)
    Dim hdr As Variant
    hdr = wsData.Range("A2:ZZ2").Value2

    Dim colDoS As Long, colDate As Long
    colDoS = FindHeaderColByCandidatesInHdr(hdr, Array("DoS"))
    colDate = FindHeaderColByCandidatesInHdr(hdr, Array("Date"))

    With ws
        .Columns("A").ColumnWidth = 22
        .Columns("B").ColumnWidth = 18
        .Columns("C").ColumnWidth = 12
        .Columns("D").ColumnWidth = 18
        .Columns("E").ColumnWidth = 14
        .Columns("F").ColumnWidth = 6
        .Columns("G").ColumnWidth = 3.5
        .Columns("H").ColumnWidth = 8
        .Columns("I").ColumnWidth = 18
        .Columns("J").ColumnWidth = 18
        .Columns("K").ColumnWidth = 18

        .Range("A1").Value = "days"
        If colDoS > 0 Then
            .Range("B1").Formula2Local = "=MAX('" & wsData.Name & "'!" & ColLetter(colDoS) & ":" & ColLetter(colDoS) & ")-'" & wsData.Name & "'!" & ColLetter(colDoS) & "3+1"
        ElseIf colDate > 0 Then
            .Range("B1").Formula2Local = "=MAX('" & wsData.Name & "'!" & ColLetter(colDate) & "3:" & ColLetter(colDate) & lastRow & ")-MIN('" & wsData.Name & "'!" & ColLetter(colDate) & "3:" & ColLetter(colDate) & lastRow & ")+1"
        Else
            .Range("B1").Value = 0
        End If
        .Range("A2").Value = "years"
        .Range("B2").Formula2Local = "=B1/365.25"

        .Range("A4").Value = "Custom start date"
        .Range("B4").Value = vbNullString
        .Range("A5").Value = "Custom end date"
        .Range("B5").Value = vbNullString

        .Range("M1").Value = "__source_sheet"
        .Range("M2").Value = wsData.Name
        .Columns("M").Hidden = True

        AddFullRangeButton ws
        ForceButtonsToPersonal ws

        .Range("H1").Value = "Year"
        .Range("I1").Value = "Irr. season start"
        .Range("J1").Value = "Irr. season end"
        .Range("K1").Value = "Automatically calculated as the day before the first irrigation and the day after the last one each year"
        .Range("H1:J1").Font.Bold = True
        .Range("K1").WrapText = False

        .Range("B7").Value = "Total"
        .Range("C7").Value = "Per year"
        .Range("D7").Value = "Irr. season avg."
        .Range("E7").Value = "Custom"
        .Range("B7:E7").Font.Bold = True

        ' ---- Labels (new order) ----
        .Range("A8").Value = "Rain"
        .Range("A9").Value = "Irrigation"
        .Range("A10").Value = "Interception"
        .Range("A11").Value = "Runoff"
        .Range("A12").Value = "Infiltration"

        .Range("A13").Value = "Gw recharge"
        .Range("A14").Value = "Transpiration"
        .Range("A15").Value = "Evaporation"

        .Range("A16").Value = "Soil storage change"
        .Range("A17").Value = "Pond storage change"

        .Range("F8:F17").Value = "mm"

        .Rows(18).ClearContents
        .Range("A19").Value = "Residual"
        .Range("F19").Value = "mm"

        .Range("D20:E20").ClearContents

        ' Separators
        AddSepTop .Range("A8:F8")                ' optional top line
        AddSepBottomThick .Range("A9:F9")       ' after irrigation / before interception
        AddSepBottom .Range("A12:F12")          ' after infiltration
        AddSepBottom .Range("A15:F15")          ' after evaporation
        AddSepTop .Range("A16:F16")             ' before storage changes
        AddSepBottom .Range("A17:F17")

    End With
End Sub

Private Sub AddSepBottom(ByVal rng As Range)
    With rng.Borders(xlEdgeBottom)
        .LineStyle = xlContinuous
        .Weight = xlMedium
    End With
End Sub

Private Sub AddSepBottomThick(ByVal rng As Range)
    With rng.Borders(xlEdgeBottom)
        .LineStyle = xlContinuous
        .Weight = xlThick
    End With
End Sub

Private Sub AddSepTop(ByVal rng As Range)
    With rng.Borders(xlEdgeTop)
        .LineStyle = xlContinuous
        .Weight = xlMedium
    End With
End Sub

' ----------------------------
' Compute + fill values
' ----------------------------
Private Sub FillTotalsAndDerived(ByVal wsStats As Worksheet, ByVal wsData As Worksheet, ByVal dataName As String, ByVal lastRow As Long)
    Dim hdr As Variant
    hdr = wsData.Range("A2:ZZ2").Value2

    Dim colDate As Long, colPond As Long, colIrr As Long, colRain As Long
    Dim colInterception As Long, colRunoff As Long, colInfiltration As Long, colEvaporation As Long
    Dim colPreferentialBottom As Long
    Dim percCols() As Long, tranCols() As Long, wcontCols() As Long, preferentialReceivedCols() As Long

    ResolveSourceColumns wsData, hdr, colDate, colPond, colIrr, colRain, colInterception, colRunoff, colInfiltration, colEvaporation, colPreferentialBottom, percCols, tranCols, wcontCols, preferentialReceivedCols

    ' --- Single-column totals (direct from CSV columns)
    wsStats.Range("B8").Formula2Local = "=SOMMA('" & dataName & "'!" & ColLetter(colRain) & "3:" & ColLetter(colRain) & lastRow & ")"          ' Rain
    wsStats.Range("B9").Formula2Local = "=SOMMA('" & dataName & "'!" & ColLetter(colIrr) & "3:" & ColLetter(colIrr) & lastRow & ")"            ' Irrigation
    wsStats.Range("B10").Formula2Local = "=SOMMA('" & dataName & "'!" & ColLetter(colInterception) & "3:" & ColLetter(colInterception) & lastRow & ")" ' Interception
    wsStats.Range("B11").Formula2Local = "=SOMMA('" & dataName & "'!" & ColLetter(colRunoff) & "3:" & ColLetter(colRunoff) & lastRow & ")"     ' Runoff
    wsStats.Range("B12").Formula2Local = TotalInfiltrationAllRowsLocal(dataName, colInfiltration, preferentialReceivedCols, lastRow) ' Matrix + preferential infiltration received by layers
    wsStats.Range("B15").Formula2Local = "=SOMMA('" & dataName & "'!" & ColLetter(colEvaporation) & "3:" & ColLetter(colEvaporation) & lastRow & ")" ' Evaporation

    ' --- Multi-column totals (VBA)
    ' Matrix recharge uses the rightmost Perc.* column; preferential bottom flow is added separately.
    Dim dat As Variant
    dat = wsData.Range("A3:ZZ" & lastRow).Value2

    Dim totPerc As Double, totTran As Double, wcontChange As Double, pondChange As Double

    ' Recharge = deepest matrix percolation + preferential bottom flow
    If HasAny(percCols) Then totPerc = SumColAllRows(dat, RightMostCol(percCols))
    If colPreferentialBottom > 0 Then totPerc = totPerc + SumColAllRows(dat, colPreferentialBottom)

    ' Tran totals (sum all layers)
    Dim r As Long
    For r = 1 To UBound(dat, 1)
        totTran = totTran + SumRowAcrossCols(dat, r, tranCols)
    Next r

    ' Storage changes
    wcontChange = SumLastMinusFirstAcrossCols(dat, wcontCols)
    pondChange = NzD(dat(UBound(dat, 1), colPond)) - NzD(dat(1, colPond))

    ' Write multi-col totals
    wsStats.Range("B13").Value = totPerc       ' Gw recharge
    wsStats.Range("B14").Value = totTran       ' Transpiration
    wsStats.Range("B16").Value = wcontChange   ' Soil storage change
    wsStats.Range("B17").Value = pondChange    ' Pond storage change

    ' --- Per-year
    wsStats.Range("C8").Formula2Local = "=B8/$B$2"
    wsStats.Range("C9").Formula2Local = "=B9/$B$2"
    wsStats.Range("C10").Formula2Local = "=B10/$B$2"
    wsStats.Range("C11").Formula2Local = "=B11/$B$2"
    wsStats.Range("C12").Formula2Local = "=B12/$B$2"
    wsStats.Range("C13").Formula2Local = "=B13/$B$2"
    wsStats.Range("C14").Formula2Local = "=B14/$B$2"
    wsStats.Range("C15").Formula2Local = "=B15/$B$2"
    wsStats.Range("C16").Formula2Local = "=B16/$B$2"
    wsStats.Range("C17").Formula2Local = "=B17/$B$2"

    ' --- Irrigation-season averages (dynamic; responds to I/J edits)
    wsStats.Range("D8").Formula2Local = SeasonAvg_MatrixLocal(dataName, colDate, colRain, lastRow)           ' Rain
    wsStats.Range("D9").Formula2Local = SeasonAvg_MatrixLocal(dataName, colDate, colIrr, lastRow)            ' Irrigation
    wsStats.Range("D10").Formula2Local = SeasonAvg_MatrixLocal(dataName, colDate, colInterception, lastRow)  ' Interception
    wsStats.Range("D11").Formula2Local = SeasonAvg_MatrixLocal(dataName, colDate, colRunoff, lastRow)        ' Runoff
    wsStats.Range("D12").Formula2Local = TotalInfiltrationSeasonAvgLocal(dataName, colDate, colInfiltration, preferentialReceivedCols, lastRow) ' Matrix + preferential infiltration received by layers
    wsStats.Range("D15").Formula2Local = SeasonAvg_MatrixLocal(dataName, colDate, colEvaporation, lastRow)   ' Evaporation

    ' D13 recharge = deepest matrix percolation + preferential bottom flow
    wsStats.Range("D13").Formula2Local = RechargeSeasonAvgLocal(dataName, colDate, RightMostCol(percCols), colPreferentialBottom, lastRow)

    ' D14 Tran (sum all)
    wsStats.Range("D14").Formula2Local = SeasonAvg_AcrossCols_MatrixLocal(dataName, colDate, tranCols, lastRow)

    ' D16 soil storage change (helpers) + D17 pond change
    SetupSeasonStorageHelpers wsStats, dataName, colDate, wcontCols, lastRow
    wsStats.Range("D17").Formula2Local = SeasonAvg_PondChangeLocal(dataName, colDate, colPond, lastRow)

    ' --- Custom totals (dynamic; responds to B4:B5)
    FillCustomPeriodFormulas wsStats, wsData, dataName, lastRow

    ' --- Residual
    ' Residual = Rain + Irrigation - Interception - Runoff - Evap - Transp - Recharge - SoilStorageChange - PondStorageChange
    wsStats.Range("B19").Formula2Local = "=B8 + B9 - B10 - B11 - B15 - B14 - B13 - B16 - B17"
    wsStats.Range("C19").Formula2Local = "=C8 + C9 - C10 - C11 - C15 - C14 - C13 - C16 - C17"
    wsStats.Range("D19").Formula2Local = "=D8 + D9 - D10 - D11 - D15 - D14 - D13 - D16 - D17"
    wsStats.Range("E19").Formula2Local = "=E8 + E9 - E10 - E11 - E15 - E14 - E13 - E16 - E17"

    ' --- Formats
    wsStats.Range("B8:E19").NumberFormat = "0.0000"
    wsStats.Columns("A").AutoFit
    wsStats.Columns("B").AutoFit
    wsStats.Columns("C").AutoFit
    wsStats.Columns("E").AutoFit
    wsStats.Columns("F").ColumnWidth = 6
    wsStats.Columns("D").ColumnWidth = 18
End Sub

' ----------------------------
' CUSTOM PERIOD (E column)
' ----------------------------
Private Sub FillCustomPeriodStats(ByVal wsData As Worksheet, ByVal wsStats As Worksheet, ByVal lastRow As Long)
    Dim sStart As Double, sEnd As Double
    If Not IsDate(wsStats.Range("B4").Value) Or Not IsDate(wsStats.Range("B5").Value) Then
        wsStats.Range("E8:E17").Value = vbNullString
        Exit Sub
    End If

    sStart = CDbl(wsStats.Range("B4").Value)
    sEnd = CDbl(wsStats.Range("B5").Value)

    Dim hdr As Variant, dat As Variant
    hdr = wsData.Range("A2:ZZ2").Value2
    dat = wsData.Range("A3:ZZ" & lastRow).Value2

    Dim colDate As Long, colPond As Long, colIrr As Long, colRain As Long
    Dim colInterception As Long, colRunoff As Long, colInfiltration As Long, colEvaporation As Long
    Dim colPreferentialBottom As Long
    Dim percCols() As Long, tranCols() As Long, wcontCols() As Long, preferentialReceivedCols() As Long

    ResolveSourceColumns wsData, hdr, colDate, colPond, colIrr, colRain, colInterception, colRunoff, colInfiltration, colEvaporation, colPreferentialBottom, percCols, tranCols, wcontCols, preferentialReceivedCols

    Dim totRain As Double, totIrr As Double, totInt As Double, totRun As Double, totInf As Double
    Dim totPerc As Double, totTran As Double, totEva As Double, totWchg As Double, totPchg As Double

    ComputeOneSeason dat, colDate, colPond, colIrr, colRain, colInterception, colRunoff, colInfiltration, colEvaporation, colPreferentialBottom, percCols, tranCols, wcontCols, preferentialReceivedCols, sStart, sEnd, _
        totRain, totIrr, totInt, totRun, totInf, totPerc, totTran, totEva, totWchg, totPchg

    wsStats.Range("E8").Value = totRain
    wsStats.Range("E9").Value = totIrr
    wsStats.Range("E10").Value = totInt
    wsStats.Range("E11").Value = totRun
    wsStats.Range("E12").Value = totInf
    wsStats.Range("E13").Value = totPerc
    wsStats.Range("E14").Value = totTran
    wsStats.Range("E15").Value = totEva
    wsStats.Range("E16").Value = totWchg
    wsStats.Range("E17").Value = totPchg
End Sub

' ----------------------------
' Data normalization (dates)
' ----------------------------
Private Sub NormalizeIdrAgraCsvDatesOnly(ByVal ws As Worksheet)
    Dim hdr As Variant
    hdr = ws.Range("A2:ZZ2").Value2

    Dim colDate As Long
    colDate = FindHeaderColByCandidatesInHdr(hdr, Array("Date"))
    If colDate <= 0 Then colDate = 2

    Dim lastRow As Long, r As Long
    Dim v As Variant, dt As Double

    lastRow = ws.Cells(ws.Rows.Count, colDate).End(xlUp).Row
    If lastRow < 3 Then Exit Sub

    For r = 3 To lastRow
        v = ws.Cells(r, colDate).Value2
        If IsNumeric(v) Then GoTo NextR
        If TryGetExcelDate(v, dt) Then ws.Cells(r, colDate).Value = dt
NextR:
    Next r

    ws.Range(ws.Cells(3, colDate), ws.Cells(lastRow, colDate)).NumberFormat = "yyyy-mm-dd"
End Sub

Private Function TryGetExcelDate(ByVal v As Variant, ByRef dt As Double) As Boolean
    On Error GoTo fail
    If IsEmpty(v) Or v = vbNullString Then GoTo fail

    If IsNumeric(v) Then
        dt = CDbl(v)
        If dt > 0 Then TryGetExcelDate = True: Exit Function
    End If

    If IsDate(v) Then
        dt = CDbl(CDate(v))
        TryGetExcelDate = True
        Exit Function
    End If

    If VarType(v) = vbString Then
        Dim s As String: s = Trim$(CStr(v))
        s = Replace$(s, "/", "-")
        If Len(s) >= 10 Then
            Dim yy As Integer, mm As Integer, dd As Integer
            yy = CInt(Left$(s, 4))
            mm = CInt(Mid$(s, 6, 2))
            dd = CInt(Mid$(s, 9, 2))
            dt = CDbl(DateSerial(yy, mm, dd))
            TryGetExcelDate = True
            Exit Function
        End If
    End If
fail:
    TryGetExcelDate = False
End Function

' ----------------------------
' Multi-column totals
' Matrix recharge uses only the rightmost Perc.* column; preferential bottom flow is then added.
' ----------------------------
Private Sub ComputeMultiColumnTotals(ByVal wsData As Worksheet, ByVal lastRow As Long, _
                                    ByRef totPerc As Double, ByRef totTran As Double, _
                                    ByRef wcontChange As Double, ByRef pondChange As Double)

    Dim hdr As Variant, dat As Variant
    hdr = wsData.Range("A2:ZZ2").Value2
    dat = wsData.Range("A3:ZZ" & lastRow).Value2

    Dim colDate As Long, colPond As Long, colIrr As Long, colRain As Long
    Dim colInterception As Long, colRunoff As Long, colInfiltration As Long, colEvaporation As Long
    Dim colPreferentialBottom As Long
    Dim percCols() As Long, tranCols() As Long, wcontCols() As Long, preferentialReceivedCols() As Long

    ResolveSourceColumns wsData, hdr, colDate, colPond, colIrr, colRain, colInterception, colRunoff, colInfiltration, colEvaporation, colPreferentialBottom, percCols, tranCols, wcontCols, preferentialReceivedCols

    ' Recharge = deepest matrix percolation + preferential bottom flow
    If HasAny(percCols) Then totPerc = SumColAllRows(dat, RightMostCol(percCols))
    If colPreferentialBottom > 0 Then totPerc = totPerc + SumColAllRows(dat, colPreferentialBottom)

    ' Tran = sum all layers
    Dim i As Long
    For i = 1 To UBound(dat, 1)
        totTran = totTran + SumRowAcrossCols(dat, i, tranCols)
    Next i

    ' Storage changes
    wcontChange = SumLastMinusFirstAcrossCols(dat, wcontCols)
    pondChange = NzD(dat(UBound(dat, 1), colPond)) - NzD(dat(1, colPond))
End Sub

Private Sub ResolveSourceColumns(ByVal wsData As Worksheet, ByVal hdr As Variant, _
                                 ByRef colDate As Long, ByRef colPond As Long, ByRef colIrr As Long, ByRef colRain As Long, _
                                 ByRef colInterception As Long, ByRef colRunoff As Long, ByRef colInfiltration As Long, ByRef colEvaporation As Long, _
                                 ByRef colPreferentialBottom As Long, ByRef percCols() As Long, ByRef tranCols() As Long, _
                                 ByRef wcontCols() As Long, ByRef preferentialReceivedCols() As Long)

    colDate = FindHeaderColByCandidatesInHdr(hdr, Array("Date"))
    colPond = FindHeaderColByCandidatesInHdr(hdr, Array("pond height (mm)", "pond height"))
    colIrr = FindHeaderColByCandidatesInHdr(hdr, Array("irrigation (mm)", "irrigation"))
    colRain = FindHeaderColByCandidatesInHdr(hdr, Array("rain (mm)", "rain"))
    colInterception = FindHeaderColByCandidatesInHdr(hdr, Array("intercept. (mm)", "interception (mm)", "intercept (mm)", "intercept.", "interception"))
    colRunoff = FindHeaderColByCandidatesInHdr(hdr, Array("runoff (mm)", "runoff"))
    colInfiltration = FindHeaderColByCandidatesInHdr(hdr, Array("Infiltr. (mm)", "Infiltr.", "Infiltration (mm)", "Infiltration"))
    colEvaporation = FindHeaderColByCandidatesInHdr(hdr, Array("Evap. (mm)", "Evap.", "Evaporation (mm)", "Evaporation"))
    colPreferentialBottom = FindHeaderColByCandidatesInHdr(hdr, Array("Pref.bottom(mm)", "Preferential bottom (mm)", "Preferential bottom"))

    If colDate <= 0 Then colDate = 2
    If colPond <= 0 Then colPond = 3
    If colIrr <= 0 Then colIrr = 4
    If colRain <= 0 Then colRain = 5
    If colInterception <= 0 Then colInterception = 6
    If colRunoff <= 0 Then colRunoff = 7
    If colInfiltration <= 0 Then colInfiltration = 8
    If colEvaporation <= 0 Then colEvaporation = 9

    percCols = FindColsByPrefix(hdr, "Perc")
    tranCols = FindColsByPrefix(hdr, "Tran")
    wcontCols = FindColsByPrefix(hdr, "Wcont")
    preferentialReceivedCols = FindColsByPrefix(hdr, "Pref.received")
End Sub

Private Function FindHeaderColByCandidatesInHdr(ByVal hdr As Variant, ByVal candidates As Variant) As Long
    Dim c As Long, i As Long
    Dim key As String, candKey As String

    For c = 1 To UBound(hdr, 2)
        key = NormalizeHeaderKey(CStr(hdr(1, c)))
        If Len(key) > 0 Then
            For i = LBound(candidates) To UBound(candidates)
                candKey = NormalizeHeaderKey(CStr(candidates(i)))
                If key = candKey Then
                    FindHeaderColByCandidatesInHdr = c
                    Exit Function
                End If
            Next i
        End If
    Next c

    FindHeaderColByCandidatesInHdr = 0
End Function

Private Function FindColsByPrefix(ByVal hdr As Variant, ByVal prefix As String) As Long()
    Dim tmp() As Long, n As Long
    Dim c As Long, s As String, p As String

    ReDim tmp(1 To 1)
    tmp(1) = 0
    n = 0
    p = NormalizeHeaderKey(prefix)

    For c = 1 To UBound(hdr, 2)
        s = NormalizeHeaderKey(CStr(hdr(1, c)))
        If Len(s) >= Len(p) Then
            If Left$(s, Len(p)) = p Then
                If n = 0 Then
                    n = 1
                    tmp(1) = c
                Else
                    n = n + 1
                    ReDim Preserve tmp(1 To n)
                    tmp(n) = c
                End If
            End If
        End If
    Next c

    FindColsByPrefix = tmp
End Function

Private Function NormalizeHeaderKey(ByVal s As String) As String
    Dim i As Long, ch As String, outS As String
    s = LCase$(Trim$(s))

    For i = 1 To Len(s)
        ch = Mid$(s, i, 1)
        If ch Like "[a-z0-9]" Then
            outS = outS & ch
        End If
    Next i

    NormalizeHeaderKey = outS
End Function

Private Function RightMostCol(ByRef cols() As Long) As Long
    Dim k As Long, m As Long
    m = -1

    If Not HasAny(cols) Then
        RightMostCol = 0
        Exit Function
    End If

    For k = LBound(cols) To UBound(cols)
        If cols(k) > m Then m = cols(k)
    Next k

    RightMostCol = IIf(m < 0, 0, m)
End Function

Private Function SumColAllRows(ByRef dat As Variant, ByVal colIdx As Long) As Double
    Dim r As Long, s As Double
    If colIdx <= 0 Then Exit Function
    For r = 1 To UBound(dat, 1)
        s = s + NzD(dat(r, colIdx))
    Next r
    SumColAllRows = s
End Function

Private Function NzD(ByVal v As Variant) As Double
    If IsError(v) Or IsEmpty(v) Or v = vbNullString Then
        NzD = 0#
    ElseIf IsNumeric(v) Then
        NzD = CDbl(v)
    Else
        NzD = 0#
    End If
End Function

Private Function SumRowAcrossCols(ByRef dat As Variant, ByVal rowIdx As Long, ByRef cols() As Long) As Double
    Dim s As Double, k As Long
    If Not HasAny(cols) Then Exit Function
    For k = LBound(cols) To UBound(cols)
        s = s + NzD(dat(rowIdx, cols(k)))
    Next k
    SumRowAcrossCols = s
End Function

Private Function SumLastMinusFirstAcrossCols(ByRef dat As Variant, ByRef cols() As Long) As Double
    Dim firstRow As Long: firstRow = 1
    Dim lastRow As Long: lastRow = UBound(dat, 1)

    Dim s As Double, k As Long
    If Not HasAny(cols) Then Exit Function
    For k = LBound(cols) To UBound(cols)
        s = s + (NzD(dat(lastRow, cols(k))) - NzD(dat(firstRow, cols(k))))
    Next k
    SumLastMinusFirstAcrossCols = s
End Function

' ----------------------------
' Season averages (VBA)
' Matrix recharge uses only the rightmost Perc.* column; preferential bottom flow is then added.
' ----------------------------
Private Sub ComputeSeasonAverages(ByVal wsData As Worksheet, ByVal wsStats As Worksheet, ByVal lastRow As Long, _
                                 ByRef avgRain As Double, ByRef avgIrr As Double, ByRef avgInt As Double, _
                                 ByRef avgRun As Double, ByRef avgInf As Double, ByRef avgPerc As Double, _
                                 ByRef avgTran As Double, ByRef avgEva As Double, ByRef avgWchg As Double, _
                                 ByRef avgPchg As Double)

    Dim hdr As Variant, dat As Variant
    hdr = wsData.Range("A2:ZZ2").Value2
    dat = wsData.Range("A3:ZZ" & lastRow).Value2

    Dim colDate As Long, colPond As Long, colIrr As Long, colRain As Long
    Dim colInterception As Long, colRunoff As Long, colInfiltration As Long, colEvaporation As Long
    Dim colPreferentialBottom As Long
    Dim percCols() As Long, tranCols() As Long, wcontCols() As Long, preferentialReceivedCols() As Long

    ResolveSourceColumns wsData, hdr, colDate, colPond, colIrr, colRain, colInterception, colRunoff, colInfiltration, colEvaporation, colPreferentialBottom, percCols, tranCols, wcontCols, preferentialReceivedCols

    Dim r As Long, nSeasons As Long
    Dim sStart As Double, sEnd As Double

    Dim sumRain As Double, sumIrr As Double, sumInt As Double, sumRun As Double, sumInf As Double
    Dim sumPerc As Double, sumTran As Double, sumEva As Double, sumWchg As Double, sumPchg As Double

    r = 2
    Do While wsStats.Cells(r, "I").Value <> vbNullString And wsStats.Cells(r, "J").Value <> vbNullString
        If IsDate(wsStats.Cells(r, "I").Value) And IsDate(wsStats.Cells(r, "J").Value) Then
            sStart = CDbl(wsStats.Cells(r, "I").Value)
            sEnd = CDbl(wsStats.Cells(r, "J").Value)

            Dim totSeasonRain As Double, totSeasonIrr As Double, totSeasonInt As Double
            Dim totSeasonRun As Double, totSeasonInf As Double, totSeasonPerc As Double
            Dim totSeasonTran As Double, totSeasonEva As Double, totSeasonWchg As Double, totSeasonPchg As Double

            ComputeOneSeason dat, colDate, colPond, colIrr, colRain, colInterception, colRunoff, colInfiltration, colEvaporation, colPreferentialBottom, percCols, tranCols, wcontCols, preferentialReceivedCols, sStart, sEnd, _
                totSeasonRain, totSeasonIrr, totSeasonInt, totSeasonRun, totSeasonInf, totSeasonPerc, totSeasonTran, totSeasonEva, totSeasonWchg, totSeasonPchg

            sumRain = sumRain + totSeasonRain
            sumIrr = sumIrr + totSeasonIrr
            sumInt = sumInt + totSeasonInt
            sumRun = sumRun + totSeasonRun
            sumInf = sumInf + totSeasonInf
            sumPerc = sumPerc + totSeasonPerc
            sumTran = sumTran + totSeasonTran
            sumEva = sumEva + totSeasonEva
            sumWchg = sumWchg + totSeasonWchg
            sumPchg = sumPchg + totSeasonPchg

            nSeasons = nSeasons + 1
        End If
        r = r + 1
    Loop

    If nSeasons > 0 Then
        avgRain = sumRain / nSeasons
        avgIrr = sumIrr / nSeasons
        avgInt = sumInt / nSeasons
        avgRun = sumRun / nSeasons
        avgInf = sumInf / nSeasons
        avgPerc = sumPerc / nSeasons
        avgTran = sumTran / nSeasons
        avgEva = sumEva / nSeasons
        avgWchg = sumWchg / nSeasons
        avgPchg = sumPchg / nSeasons
    End If
End Sub

' dat columns are resolved from header names instead of fixed positions
Private Sub ComputeOneSeason( _
    ByRef dat As Variant, _
    ByVal colDate As Long, ByVal colPond As Long, ByVal colIrr As Long, ByVal colRain As Long, _
    ByVal colInterception As Long, ByVal colRunoff As Long, ByVal colInfiltration As Long, ByVal colEvaporation As Long, _
    ByVal colPreferentialBottom As Long, ByRef percCols() As Long, ByRef tranCols() As Long, _
    ByRef wcontCols() As Long, ByRef preferentialReceivedCols() As Long, _
    ByVal sStart As Double, ByVal sEnd As Double, _
    ByRef outRain As Double, ByRef outIrr As Double, ByRef outInt As Double, ByRef outRun As Double, _
    ByRef outInf As Double, ByRef outPerc As Double, ByRef outTran As Double, _
    ByRef outEva As Double, ByRef outWchg As Double, ByRef outPchg As Double _
)
    Dim i As Long
    Dim firstHit As Long: firstHit = 0
    Dim lastHit As Long: lastHit = 0
    Dim storageStartIdx As Long: storageStartIdx = 0

    Dim percCol As Long
    percCol = RightMostCol(percCols) ' deepest only

    For i = 1 To UBound(dat, 1)
        Dim d As Double
        d = NzD(dat(i, colDate))
        If d >= sStart And d <= sEnd Then
            If firstHit = 0 Then firstHit = i
            lastHit = i

            outIrr = outIrr + NzD(dat(i, colIrr))
            outRain = outRain + NzD(dat(i, colRain))
            outInt = outInt + NzD(dat(i, colInterception))
            outRun = outRun + NzD(dat(i, colRunoff))
            outInf = outInf + NzD(dat(i, colInfiltration)) + SumRowAcrossCols(dat, i, preferentialReceivedCols)
            outEva = outEva + NzD(dat(i, colEvaporation))

            If percCol > 0 Then outPerc = outPerc + NzD(dat(i, percCol))
            If colPreferentialBottom > 0 Then outPerc = outPerc + NzD(dat(i, colPreferentialBottom))
            outTran = outTran + SumRowAcrossCols(dat, i, tranCols)
        End If
    Next i

    If firstHit > 0 And lastHit > 0 Then
        storageStartIdx = firstHit

        For i = 1 To firstHit - 1
            If CLng(NzD(dat(i, colDate))) = CLng(sStart - 1) Then
                storageStartIdx = i
            End If
        Next i

        outWchg = SumRowAcrossCols(dat, lastHit, wcontCols) - SumRowAcrossCols(dat, storageStartIdx, wcontCols)
        outPchg = NzD(dat(lastHit, colPond)) - NzD(dat(storageStartIdx, colPond))
    End If
End Sub

' ----------------------------
' Year table builder call (PERSONAL)
' ----------------------------
Private Sub BuildYearTableAndButtons(ByVal wsStats As Worksheet, ByVal wsData As Worksheet, ByVal lastRow As Long)
    Dim hdr As Variant
    hdr = wsData.Range("A2:ZZ2").Value2

    Dim colDate As Long, colPond As Long, colIrr As Long, colRain As Long
    Dim colInterception As Long, colRunoff As Long, colInfiltration As Long, colEvaporation As Long
    Dim colPreferentialBottom As Long
    Dim percCols() As Long, tranCols() As Long, wcontCols() As Long, preferentialReceivedCols() As Long

    ResolveSourceColumns wsData, hdr, colDate, colPond, colIrr, colRain, colInterception, colRunoff, colInfiltration, colEvaporation, colPreferentialBottom, percCols, tranCols, wcontCols, preferentialReceivedCols

    DeleteButtonsByPrefixes wsStats, Array("btnYear_", "btnSetSeason_")
    wsStats.Range("H2:K200").ClearContents

    Dim years() As Long, minD() As Double, maxD() As Double, firstIrr() As Double, lastIrr() As Double
    Dim n As Long, r As Long, idx As Long
    Dim d As Double, y As Long, irr As Double

    For r = 3 To lastRow
        If IsNumeric(wsData.Cells(r, colDate).Value2) Then
            d = CDbl(wsData.Cells(r, colDate).Value2)
            y = Year(CDate(d))
            idx = YearArrayIndex(years, n, y)

            If idx = 0 Then
                n = n + 1
                ReDim Preserve years(1 To n)
                ReDim Preserve minD(1 To n)
                ReDim Preserve maxD(1 To n)
                ReDim Preserve firstIrr(1 To n)
                ReDim Preserve lastIrr(1 To n)
                years(n) = y
                minD(n) = d
                maxD(n) = d
                idx = n
            Else
                If d < minD(idx) Then minD(idx) = d
                If d > maxD(idx) Then maxD(idx) = d
            End If

            If colIrr > 0 Then
                irr = NzD(wsData.Cells(r, colIrr).Value2)
                If irr > 0 Then
                    If firstIrr(idx) = 0 Or d < firstIrr(idx) Then firstIrr(idx) = d
                    If lastIrr(idx) = 0 Or d > lastIrr(idx) Then lastIrr(idx) = d
                End If
            End If
        End If
    Next r

    If n = 0 Then Exit Sub

    SortYearArrays years, minD, maxD, firstIrr, lastIrr, n

    Dim outRow As Long
    For idx = 1 To n
        outRow = idx + 1

        wsStats.Cells(outRow, "H").Value = years(idx)

        If firstIrr(idx) > 0 And lastIrr(idx) > 0 Then
            wsStats.Cells(outRow, "I").Value = firstIrr(idx) - 1
            wsStats.Cells(outRow, "J").Value = lastIrr(idx) + 1
        Else
            wsStats.Cells(outRow, "I").Value = vbNullString
            wsStats.Cells(outRow, "J").Value = vbNullString
        End If

        wsStats.Range("I" & outRow & ":J" & outRow).NumberFormat = "dd-mm-yyyy"
        AddButton wsStats, "btnYear_" & years(idx) & "_" & outRow, wsStats.Cells(outRow, "H"), CStr(years(idx)), "SetB4B5_FromYearButton"

        If firstIrr(idx) > 0 And lastIrr(idx) > 0 Then
            AddButton wsStats, "btnSetSeason_" & years(idx) & "_" & outRow, wsStats.Cells(outRow, "K"), "set as custom", "SetB4B5_FromButtonCell"
        End If
    Next idx
End Sub

Private Function GetExistingSheetName(ByVal wb As Workbook, ByVal baseName As String) As String
    Dim ws As Worksheet
    For Each ws In wb.Worksheets
        If LCase$(ws.Name) = LCase$(baseName) Then
            GetExistingSheetName = ws.Name
            Exit Function
        End If
    Next ws
End Function

Private Function AddOrReuseSheet(ByVal wb As Workbook, ByVal baseName As String) As Worksheet
    Dim nm As String, i As Long
    nm = GetExistingSheetName(wb, baseName)
    If Len(nm) > 0 Then
        Set AddOrReuseSheet = wb.Worksheets(nm)
        Exit Function
    End If

    nm = baseName
    i = 1
    Do While SheetExists(wb, nm)
        i = i + 1
        nm = baseName & "_" & i
    Loop

    Set AddOrReuseSheet = wb.Worksheets.Add(After:=wb.Worksheets(wb.Worksheets.Count))
    AddOrReuseSheet.Name = nm
End Function

Private Sub AddFullRangeButton(ByVal ws As Worksheet)
    DeleteButtonsByPrefixes ws, Array("btnFullRange", "btnStartBack", "btnStartForward", "btnEndBack", "btnEndForward")

    AddButton ws, "btnStartBack", ws.Range("C4"), "-1", "NudgeCustomStartBack"
    AddButton ws, "btnStartForward", ws.Range("D4"), "+1", "NudgeCustomStartForward"
    AddButton ws, "btnEndBack", ws.Range("C5"), "-1", "NudgeCustomEndBack"
    AddButton ws, "btnEndForward", ws.Range("D5"), "+1", "NudgeCustomEndForward"
    AddButton ws, "btnFullRange", ws.Range("E4:E5"), "full", "SetB4B5_ToOldestNewestDates"
End Sub

Private Sub ForceButtonsToPersonal(ByVal ws As Worksheet)
    ' Kept with its old name for compatibility. Buttons now point to a single dispatcher in this module.
    Dim shp As Shape
    For Each shp In ws.Shapes
        On Error Resume Next
        If shp.Type = msoFormControl Then
            If shp.FormControlType = xlButtonControl Then
                If Left$(shp.Name, 8) = "btnYear_" Or _
                   Left$(shp.Name, 13) = "btnSetSeason_" Or _
                   shp.Name = "btnFullRange" Or _
                   shp.Name = "btnStartBack" Or _
                   shp.Name = "btnStartForward" Or _
                   shp.Name = "btnEndBack" Or _
                   shp.Name = "btnEndForward" Then
                    shp.OnAction = ThisMacroRef("HandleStatsButton")
                End If
            End If
        End If
        On Error GoTo 0
    Next shp
End Sub

Private Sub AddButton(ByVal ws As Worksheet, ByVal buttonName As String, ByVal tgt As Range, ByVal caption As String, ByVal macroName As String)
    On Error Resume Next
    ws.Shapes(buttonName).Delete
    On Error GoTo 0

    Dim btn As Shape
    Set btn = ws.Shapes.AddFormControl(Type:=xlButtonControl, _
                                       Left:=tgt.Left + 1.5, _
                                       Top:=tgt.Top + 1.5, _
                                       Width:=tgt.Width - 3, _
                                       Height:=tgt.Height - 3)
    btn.Name = buttonName
    btn.Placement = xlMoveAndSize
    btn.TextFrame.Characters.Text = caption
    btn.OnAction = ThisMacroRef("HandleStatsButton")
End Sub

Private Sub DeleteButtonsByPrefixes(ByVal ws As Worksheet, ByVal prefixes As Variant)
    Dim i As Long, p As Long
    Dim nm As String

    For i = ws.Shapes.Count To 1 Step -1
        nm = ws.Shapes(i).Name
        For p = LBound(prefixes) To UBound(prefixes)
            If Left$(nm, Len(CStr(prefixes(p)))) = CStr(prefixes(p)) Then
                ws.Shapes(i).Delete
                Exit For
            End If
        Next p
    Next i
End Sub

Private Function ThisMacroRef(ByVal macroName As String) As String
    ThisMacroRef = "'" & ThisWorkbook.Name & "'!" & macroName
End Function

Private Function YearArrayIndex(ByRef years() As Long, ByVal n As Long, ByVal y As Long) As Long
    Dim i As Long
    If n <= 0 Then Exit Function

    For i = 1 To n
        If years(i) = y Then
            YearArrayIndex = i
            Exit Function
        End If
    Next i
End Function

Private Sub SortYearArrays(ByRef years() As Long, ByRef minD() As Double, ByRef maxD() As Double, _
                           ByRef firstIrr() As Double, ByRef lastIrr() As Double, ByVal n As Long)
    Dim i As Long, j As Long
    Dim ty As Long, td As Double

    For i = 1 To n - 1
        For j = i + 1 To n
            If years(j) < years(i) Then
                ty = years(i): years(i) = years(j): years(j) = ty

                td = minD(i): minD(i) = minD(j): minD(j) = td
                td = maxD(i): maxD(i) = maxD(j): maxD(j) = td
                td = firstIrr(i): firstIrr(i) = firstIrr(j): firstIrr(j) = td
                td = lastIrr(i): lastIrr(i) = lastIrr(j): lastIrr(j) = td
            End If
        Next j
    Next i
End Sub

Public Sub HandleStatsButton()
    Dim callerName As String
    callerName = CStr(Application.Caller)

    Select Case True
        Case Left$(callerName, 8) = "btnYear_"
            SetB4B5_FromYearButton
        Case Left$(callerName, 13) = "btnSetSeason_"
            SetB4B5_FromButtonCell
        Case callerName = "btnFullRange"
            SetB4B5_ToOldestNewestDates
        Case callerName = "btnStartBack"
            NudgeCustomStartBack
        Case callerName = "btnStartForward"
            NudgeCustomStartForward
        Case callerName = "btnEndBack"
            NudgeCustomEndBack
        Case callerName = "btnEndForward"
            NudgeCustomEndForward
    End Select
End Sub

Private Sub SetB4B5_FromYearButton()
    Dim ws As Worksheet
    Set ws = ActiveSheet

    Dim shp As Shape
    On Error Resume Next
    Set shp = ws.Shapes(CStr(Application.Caller))
    On Error GoTo 0
    If shp Is Nothing Then Exit Sub

    Dim rowNum As Long
    rowNum = shp.TopLeftCell.Row

    Dim y As Long
    If IsNumeric(ws.Cells(rowNum, "H").Value) Then
        y = CLng(ws.Cells(rowNum, "H").Value)
    ElseIf IsNumeric(shp.TextFrame.Characters.Text) Then
        y = CLng(shp.TextFrame.Characters.Text)
    Else
        Exit Sub
    End If

    ws.Range("B4").Value = DateSerial(y, 1, 1)
    ws.Range("B5").Value = DateSerial(y, 12, 31)
    FinishCustomPeriodChange ws
End Sub

Private Sub SetB4B5_FromButtonCell()
    Dim ws As Worksheet
    Set ws = ActiveSheet

    Dim shp As Shape
    On Error Resume Next
    Set shp = ws.Shapes(CStr(Application.Caller))
    On Error GoTo 0
    If shp Is Nothing Then Exit Sub

    Dim rowNum As Long
    rowNum = shp.TopLeftCell.Row

    If IsDate(ws.Cells(rowNum, "I").Value) And IsDate(ws.Cells(rowNum, "J").Value) Then
        ws.Range("B4").Value = ws.Cells(rowNum, "I").Value
        ws.Range("B5").Value = ws.Cells(rowNum, "J").Value
        FinishCustomPeriodChange ws
    End If
End Sub

Private Sub SetB4B5_ToOldestNewestDates()
    Dim wsStats As Worksheet
    Set wsStats = ActiveSheet

    Dim wsData As Worksheet
    Set wsData = GetSourceDataSheetFromStats(wsStats)
    If wsData Is Nothing Then Exit Sub

    Dim hdr As Variant
    hdr = wsData.Range("A2:ZZ2").Value2

    Dim colDate As Long
    colDate = FindHeaderColByCandidatesInHdr(hdr, Array("Date"))
    If colDate <= 0 Then colDate = 2

    Dim lastRow As Long
    lastRow = GetLastDataRow(wsData)
    If lastRow < 3 Then Exit Sub

    wsStats.Range("B4").Value = wsData.Cells(3, colDate).Value
    wsStats.Range("B5").Value = wsData.Cells(lastRow, colDate).Value
    FinishCustomPeriodChange wsStats
End Sub

Private Sub NudgeCustomStartBack()
    NudgeCustomDate "B4", -1
End Sub

Private Sub NudgeCustomStartForward()
    NudgeCustomDate "B4", 1
End Sub

Private Sub NudgeCustomEndBack()
    NudgeCustomDate "B5", -1
End Sub

Private Sub NudgeCustomEndForward()
    NudgeCustomDate "B5", 1
End Sub

Private Sub NudgeCustomDate(ByVal addr As String, ByVal deltaDays As Long)
    Dim ws As Worksheet
    Set ws = ActiveSheet

    If Not IsDate(ws.Range(addr).Value) Then Exit Sub

    Dim newDate As Date
    newDate = DateAdd("d", deltaDays, CDate(ws.Range(addr).Value))

    If addr = "B4" Then
        If IsDate(ws.Range("B5").Value) Then
            If newDate > CDate(ws.Range("B5").Value) Then newDate = CDate(ws.Range("B5").Value)
        End If
    ElseIf addr = "B5" Then
        If IsDate(ws.Range("B4").Value) Then
            If newDate < CDate(ws.Range("B4").Value) Then newDate = CDate(ws.Range("B4").Value)
        End If
    End If

    ws.Range(addr).Value = newDate
    FinishCustomPeriodChange ws
End Sub

Private Sub FinishCustomPeriodChange(ByVal ws As Worksheet)
    ws.Range("B4:B5").NumberFormat = "yyyy-mm-dd"
    Application.CalculateFull
End Sub

Private Function GetSourceDataSheetFromStats(ByVal wsStats As Worksheet) As Worksheet
    Dim srcName As String
    srcName = CStr(wsStats.Range("M2").Value)
    If Len(srcName) = 0 Then Exit Function

    On Error Resume Next
    Set GetSourceDataSheetFromStats = wsStats.Parent.Worksheets(srcName)
    On Error GoTo 0
End Function

Private Sub FreezeSourceSheetHeaders(ByVal ws As Worksheet)
    Dim prevSheet As Object
    Set prevSheet = ActiveSheet

    ws.Activate
    With ActiveWindow
        .FreezePanes = False
        .SplitColumn = 2   ' keeps columns A:B visible
        .SplitRow = 2      ' keeps rows 1:2 visible
        .FreezePanes = True
    End With

    prevSheet.Activate
End Sub

' ----------------------------
' Fix duplicated warmup years at the beginning of the Date column
' Example:
'   2019 repeated 3 times -> rewrites to 2017, 2018, 2019
' The last copy is kept unchanged, so the actual data stays correct.
' We only adjust the leading repeated first-year blocks.
' ----------------------------
Private Sub MakeLeadingDuplicateDatesUnique(ByVal ws As Worksheet)
    Dim hdr As Variant
    hdr = ws.Range("A2:ZZ2").Value2

    Dim colDate As Long
    colDate = FindHeaderColByCandidatesInHdr(hdr, Array("Date"))
    If colDate <= 0 Then colDate = 2

    Dim lastRow As Long
    lastRow = ws.Cells(ws.Rows.Count, colDate).End(xlUp).Row
    If lastRow < 4 Then Exit Sub

    Dim arr As Variant
    arr = ws.Range(ws.Cells(3, colDate), ws.Cells(lastRow, colDate)).Value2

    If Not IsNumeric(arr(1, 1)) Then Exit Sub

    Dim firstYear As Long
    firstYear = Year(CDate(arr(1, 1)))

    ' Find the end of the leading warmup region:
    ' we stop as soon as the year becomes greater than the first year.
    Dim warmEnd As Long, i As Long
    warmEnd = UBound(arr, 1)

    For i = 1 To UBound(arr, 1)
        If IsNumeric(arr(i, 1)) Then
            If Year(CDate(arr(i, 1))) > firstYear Then
                warmEnd = i - 1
                Exit For
            End If
        End If
    Next i

    If warmEnd <= 1 Then Exit Sub

    ' Detect restart rows from the ORIGINAL dates only
    Dim isReset() As Boolean
    ReDim isReset(1 To warmEnd)

    Dim resetCount As Long
    resetCount = 0

    For i = 2 To warmEnd
        If IsNumeric(arr(i - 1, 1)) And IsNumeric(arr(i, 1)) Then
            If CDbl(arr(i, 1)) <= CDbl(arr(i - 1, 1)) Then
                isReset(i) = True
                resetCount = resetCount + 1
            End If
        End If
    Next i

    If resetCount = 0 Then Exit Sub

    ' Rewrite blocks so the earliest copy gets the oldest year
    ' and the final copy keeps its original dates.
    Dim yearOffset As Long
    yearOffset = -resetCount

    For i = 1 To warmEnd
        If i > 1 Then
            If isReset(i) Then yearOffset = yearOffset + 1
        End If

        If IsNumeric(arr(i, 1)) Then
            arr(i, 1) = CDbl(DateAdd("yyyy", yearOffset, CDate(arr(i, 1))))
        End If
    Next i

    ws.Range(ws.Cells(3, colDate), ws.Cells(lastRow, colDate)).Value = arr
    ws.Range(ws.Cells(3, colDate), ws.Cells(lastRow, colDate)).NumberFormat = "yyyy-mm-dd"
End Sub

Private Function GetLastDataRow(ByVal ws As Worksheet) As Long
    Dim hdr As Variant
    hdr = ws.Range("A2:ZZ2").Value2

    Dim colDate As Long
    colDate = FindHeaderColByCandidatesInHdr(hdr, Array("Date"))
    If colDate <= 0 Then colDate = 2

    GetLastDataRow = ws.Cells(ws.Rows.Count, colDate).End(xlUp).Row
End Function
