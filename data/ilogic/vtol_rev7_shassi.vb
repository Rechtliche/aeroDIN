' VTOL tilt-tri, ред. 7.4 (13.11.2026: щёки Ø8 под бронзовые втулки 5×8×4) / 7.2 — УБИРАЕМОЕ ШАССИ С НАКЛОННЫМИ СТОЙКАМИ (45°). Передние стойки наклонены на 45° вперёд,
' задняя — на 45° назад (шире база опор). Стойка: ступица на D-валу Ø5 → труба Ø25×1,5 → масляный амортизатор →
' шток Ø20×1 → наконечник с шаровой опорой → шарнирная пятка Ø60 (ложится на грунт плашмя).
' Посадочный удар толкает наклонную стойку дальше наружу — момент принимает жёсткий упор: зуб ступицы ложится на упор
' вилки кронштейна (передние) / пилона (задняя). Серво KST X15-1208 через тягу поворачивает стойку на 135°
' (ход серво ≈100°) и в выпущенном положении стоит в мёртвой точке. Передние убираются назад под мотогондолу,
' задняя — вперёд под балку. Подвижные детали построены УБРАННЫМИ, в сборку ставятся выпущенными.
' Ось передней стойки x 610, z 108 (y ±750); задней — x 1310, z 40 (y 0). Земля (подошва) z ≈ −142.
Class ThisRule
Private sb As New System.Text.StringBuilder
Private folder As String
Private stlFolder As String
Private Const ZN As Double = 171.5
Private Const YN As Double = 750.0
Private Const ZT As Double = 154.5
Private Const PX As Double = 610.0
Private Const PZ As Double = 108.0
Private Const PRX As Double = 1310.0
Private Const PRZ As Double = 40.0
Private Const XB As Double = 933.0      ' центр шара пятки (передняя; задняя — на 97 мм ближе)
Private Const ZC As Double = 151.5      ' центр эллипсов сечений обтекателей (на 10 выше низа гондолы 141,5)
Private tabX() As Double = {582.66, 583.30, 584.13, 585.16, 586.39, 587.79, 601.27, 600.72, 600.24, 599.84, 599.51, 599.26}
Private tabZ() As Double = {101.94, 99.58, 97.28, 95.07, 92.96, 90.95, 101.30, 102.09, 102.92, 103.79, 104.69, 105.62}
Private stopX() As Double = {632.54, 631.31, 630.00, 628.60, 627.13, 625.58, 620.75, 621.81, 622.83, 623.79, 624.70, 625.54}
Private stopZ() As Double = {126.25, 127.67, 129.00, 130.25, 131.40, 132.46, 124.87, 124.14, 123.34, 122.48, 121.56, 120.59}
Private stopRX() As Double = {1294.42, 1292.87, 1291.40, 1290.00, 1288.69, 1287.46, 1294.46, 1295.30, 1296.21, 1297.17, 1298.19, 1299.25}
Private stopRZ() As Double = {64.46, 63.40, 62.25, 61.00, 59.67, 58.25, 52.59, 53.56, 54.48, 55.34, 56.14, 56.87}

Sub Main()
	folder = System.IO.Path.Combine(System.Environment.GetFolderPath(System.Environment.SpecialFolder.DesktopDirectory), "VTOL", "1_Model")
	stlFolder = System.IO.Path.Combine(folder, "STL")
	Safe("Очистка сборки", Sub() ClearAsm())
	Safe("Kronshtein", Sub() MakeBracket())
	Safe("Obtekatel nos", Sub() MakeCap())
	Safe("Stupica", Sub() MakeHub())
	Safe("Rychag", Sub() MakeLug("Rychag_shassi_ASA", PX, YN + 20, PZ, 16, 80))
	Safe("Rychag zad", Sub() MakeLug("Rychag_shassi_zad_ASA", PRX, -20, PRZ, 18, 110))
	Safe("Vtulka", Sub() MakeBush())
	Safe("Probka", Sub() MakePlug())
	Safe("Nakonechnik", Sub() MakeRodEnd())
	Safe("Kolco", Sub() MakeRing())
	Safe("Shar", Sub() MakeBall())
	Safe("Pyatka", Sub() MakePad())
	Safe("Obtekatel nogi pered", Sub() MakeFairF())
	Safe("Obtekatel nogi zad", Sub() MakeFairR())
	Safe("Pilon zad", Sub() MakePylon())
	Safe("Truba 25", Sub() Tube("Truba_nogi_D25x1.5_L153", 706.5, YN, PZ, 25, 22, 153))
	Safe("Truba 20 pered", Sub() Tube("Truba_nogi_pered_D20x1_L185", 827.5, YN, PZ, 20, 18, 185))
	Safe("Truba 20 zad", Sub() Tube("Truba_nogi_zad_D20x1_L88", 779, YN, PZ, 20, 18, 88))
	Safe("Amortizator", Sub() MakeShock())
	Safe("Servo", Sub() MakeServo("Servo_KST_shassi", 573, 608.5, YN, 599, 179.5, 1, 604.104, 158.100))
	Safe("Servo zad", Sub() MakeServo("Servo_KST_shassi_zad", 1300.5, 1336, 0, 1310, 100, -1, 1307.619, 76.118))
	Safe("Tyaga", Sub() MakeRod("Tyaga_shassi", 604.104, 158.100, 619.177, 94.894, YN + 20))
	Safe("Tyaga zad", Sub() MakeRod("Tyaga_shassi_zad", 1307.619, 76.118, 1302.393, 23.686, -20))
	Safe("G2 prorezi", Sub() SlotG2())
	Try
		Dim asm As AssemblyDocument = GetAsm(True)
		sb.AppendLine("Сборка: " & asm.FullFileName & " (" & asm.ComponentDefinition.Occurrences.Count & " вхождений)")
		DelGear(asm)
		Place(asm, "Kronshtein_shassi_ASA", 0.000000000, 0.000000000, 0.000000000, 1.000000000, 0.000000000, 0.000000000, 0.000000000, 1.000000000, 0.000000000, 0.000000000, 0.000000000, 1.000000000)
		Place(asm, "Kronshtein_shassi_ASA", 0.000000000, -150.000000000, 0.000000000, 1.000000000, 0.000000000, 0.000000000, 0.000000000, 1.000000000, 0.000000000, 0.000000000, 0.000000000, 1.000000000)
		Place(asm, "Obtekatel_shassi_nos_ASA", 0.000000000, 0.000000000, 0.000000000, 1.000000000, 0.000000000, 0.000000000, 0.000000000, 1.000000000, 0.000000000, 0.000000000, 0.000000000, 1.000000000)
		Place(asm, "Obtekatel_shassi_nos_ASA", 0.000000000, -150.000000000, 0.000000000, 1.000000000, 0.000000000, 0.000000000, 0.000000000, 1.000000000, 0.000000000, 0.000000000, 0.000000000, 1.000000000)
		Place(asm, "Servo_KST_shassi", 0.000000000, 0.000000000, 0.000000000, 1.000000000, 0.000000000, 0.000000000, 0.000000000, 1.000000000, 0.000000000, 0.000000000, 0.000000000, 1.000000000)
		Place(asm, "Servo_KST_shassi", 0.000000000, -150.000000000, 0.000000000, 1.000000000, 0.000000000, 0.000000000, 0.000000000, 1.000000000, 0.000000000, 0.000000000, 0.000000000, 1.000000000)
		Place(asm, "Tyaga_shassi", 0.000000000, 0.000000000, 0.000000000, 1.000000000, 0.000000000, 0.000000000, 0.000000000, 1.000000000, 0.000000000, 0.000000000, 0.000000000, 1.000000000)
		Place(asm, "Tyaga_shassi", 0.000000000, -150.000000000, 0.000000000, 1.000000000, 0.000000000, 0.000000000, 0.000000000, 1.000000000, 0.000000000, 0.000000000, 0.000000000, 1.000000000)
		Place(asm, "Stupica_nogi_ASA", 96.496760416, 0.000000000, 61.570266889, -0.707106781, 0.000000000, -0.707106781, 0.000000000, 1.000000000, 0.000000000, 0.707106781, 0.000000000, -0.707106781)
		Place(asm, "Stupica_nogi_ASA", 96.496760416, -150.000000000, 61.570266889, -0.707106781, 0.000000000, -0.707106781, 0.000000000, 1.000000000, 0.000000000, 0.707106781, 0.000000000, -0.707106781)
		Place(asm, "Rychag_shassi_ASA", 96.496760416, 0.000000000, 61.570266889, -0.707106781, 0.000000000, -0.707106781, 0.000000000, 1.000000000, 0.000000000, 0.707106781, 0.000000000, -0.707106781)
		Place(asm, "Rychag_shassi_ASA", 96.496760416, -150.000000000, 61.570266889, -0.707106781, 0.000000000, -0.707106781, 0.000000000, 1.000000000, 0.000000000, 0.707106781, 0.000000000, -0.707106781)
		Place(asm, "Truba_nogi_D25x1.5_L153", 96.496760416, 0.000000000, 61.570266889, -0.707106781, 0.000000000, -0.707106781, 0.000000000, 1.000000000, 0.000000000, 0.707106781, 0.000000000, -0.707106781)
		Place(asm, "Truba_nogi_D25x1.5_L153", 96.496760416, -150.000000000, 61.570266889, -0.707106781, 0.000000000, -0.707106781, 0.000000000, 1.000000000, 0.000000000, 0.707106781, 0.000000000, -0.707106781)
		Place(asm, "Vtulka_nogi_ASA", 96.496760416, 0.000000000, 61.570266889, -0.707106781, 0.000000000, -0.707106781, 0.000000000, 1.000000000, 0.000000000, 0.707106781, 0.000000000, -0.707106781)
		Place(asm, "Vtulka_nogi_ASA", 96.496760416, -150.000000000, 61.570266889, -0.707106781, 0.000000000, -0.707106781, 0.000000000, 1.000000000, 0.000000000, 0.707106781, 0.000000000, -0.707106781)
		Place(asm, "Probka_amort_ASA", 96.496760416, 0.000000000, 61.570266889, -0.707106781, 0.000000000, -0.707106781, 0.000000000, 1.000000000, 0.000000000, 0.707106781, 0.000000000, -0.707106781)
		Place(asm, "Probka_amort_ASA", 96.496760416, -150.000000000, 61.570266889, -0.707106781, 0.000000000, -0.707106781, 0.000000000, 1.000000000, 0.000000000, 0.707106781, 0.000000000, -0.707106781)
		Place(asm, "Truba_nogi_pered_D20x1_L185", 96.496760416, 0.000000000, 61.570266889, -0.707106781, 0.000000000, -0.707106781, 0.000000000, 1.000000000, 0.000000000, 0.707106781, 0.000000000, -0.707106781)
		Place(asm, "Truba_nogi_pered_D20x1_L185", 96.496760416, -150.000000000, 61.570266889, -0.707106781, 0.000000000, -0.707106781, 0.000000000, 1.000000000, 0.000000000, 0.707106781, 0.000000000, -0.707106781)
		Place(asm, "Amortizator_RC_92", 96.496760416, 0.000000000, 61.570266889, -0.707106781, 0.000000000, -0.707106781, 0.000000000, 1.000000000, 0.000000000, 0.707106781, 0.000000000, -0.707106781)
		Place(asm, "Amortizator_RC_92", 96.496760416, -150.000000000, 61.570266889, -0.707106781, 0.000000000, -0.707106781, 0.000000000, 1.000000000, 0.000000000, 0.707106781, 0.000000000, -0.707106781)
		Place(asm, "Nakonechnik_shtoka_ASA", 96.496760416, 0.000000000, 61.570266889, -0.707106781, 0.000000000, -0.707106781, 0.000000000, 1.000000000, 0.000000000, 0.707106781, 0.000000000, -0.707106781)
		Place(asm, "Nakonechnik_shtoka_ASA", 96.496760416, -150.000000000, 61.570266889, -0.707106781, 0.000000000, -0.707106781, 0.000000000, 1.000000000, 0.000000000, 0.707106781, 0.000000000, -0.707106781)
		Place(asm, "Kolco_sharnira_ASA", 96.496760416, 0.000000000, 61.570266889, -0.707106781, 0.000000000, -0.707106781, 0.000000000, 1.000000000, 0.000000000, 0.707106781, 0.000000000, -0.707106781)
		Place(asm, "Kolco_sharnira_ASA", 96.496760416, -150.000000000, 61.570266889, -0.707106781, 0.000000000, -0.707106781, 0.000000000, 1.000000000, 0.000000000, 0.707106781, 0.000000000, -0.707106781)
		Place(asm, "Obtekatel_nogi_pered_LW-ASA", 96.496760416, 0.000000000, 61.570266889, -0.707106781, 0.000000000, -0.707106781, 0.000000000, 1.000000000, 0.000000000, 0.707106781, 0.000000000, -0.707106781)
		Place(asm, "Obtekatel_nogi_pered_LW-ASA", 96.496760416, -150.000000000, 61.570266889, -0.707106781, 0.000000000, -0.707106781, 0.000000000, 1.000000000, 0.000000000, 0.707106781, 0.000000000, -0.707106781)
		Place(asm, "Shar_pyatki_ASA", 27.360450968, 0.000000000, 81.260450968, -0.000000000, 0.000000000, -1.000000000, 0.000000000, 1.000000000, 0.000000000, 1.000000000, 0.000000000, 0.000000000)
		Place(asm, "Shar_pyatki_ASA", 27.360450968, -150.000000000, 81.260450968, -0.000000000, 0.000000000, -1.000000000, 0.000000000, 1.000000000, 0.000000000, 1.000000000, 0.000000000, 0.000000000)
		Place(asm, "Pyatka_sharnir_ASA", 27.360450968, 0.000000000, 81.260450968, -0.000000000, 0.000000000, -1.000000000, 0.000000000, 1.000000000, 0.000000000, 1.000000000, 0.000000000, 0.000000000)
		Place(asm, "Pyatka_sharnir_ASA", 27.360450968, -150.000000000, 81.260450968, -0.000000000, 0.000000000, -1.000000000, 0.000000000, 1.000000000, 0.000000000, 1.000000000, 0.000000000, 0.000000000)
		Place(asm, "Pilon_shassi_zad_ASA", 0.000000000, 0.000000000, 0.000000000, 1.000000000, 0.000000000, 0.000000000, 0.000000000, 1.000000000, 0.000000000, 0.000000000, 0.000000000, 1.000000000)
		Place(asm, "Servo_KST_shassi_zad", 0.000000000, 0.000000000, 0.000000000, 1.000000000, 0.000000000, 0.000000000, 0.000000000, 1.000000000, 0.000000000, 0.000000000, 0.000000000, 1.000000000)
		Place(asm, "Tyaga_shassi_zad", 0.000000000, 0.000000000, 0.000000000, 1.000000000, 0.000000000, 0.000000000, 0.000000000, 1.000000000, 0.000000000, 0.000000000, 0.000000000, 1.000000000)
		Place(asm, "Rychag_shassi_zad_ASA", 226.459415460, 0.000000000, -85.802561211, -0.707106781, 0.000000000, 0.707106781, 0.000000000, 1.000000000, 0.000000000, -0.707106781, 0.000000000, -0.707106781)
		Place(asm, "Stupica_nogi_ASA", 95.503239584, 75.000000000, 54.770266889, 0.707106781, 0.000000000, -0.707106781, 0.000000000, -1.000000000, 0.000000000, -0.707106781, 0.000000000, -0.707106781)
		Place(asm, "Truba_nogi_D25x1.5_L153", 95.503239584, 75.000000000, 54.770266889, 0.707106781, 0.000000000, -0.707106781, 0.000000000, -1.000000000, 0.000000000, -0.707106781, 0.000000000, -0.707106781)
		Place(asm, "Vtulka_nogi_ASA", 95.503239584, 75.000000000, 54.770266889, 0.707106781, 0.000000000, -0.707106781, 0.000000000, -1.000000000, 0.000000000, -0.707106781, 0.000000000, -0.707106781)
		Place(asm, "Probka_amort_ASA", 95.503239584, 75.000000000, 54.770266889, 0.707106781, 0.000000000, -0.707106781, 0.000000000, -1.000000000, 0.000000000, -0.707106781, 0.000000000, -0.707106781)
		Place(asm, "Amortizator_RC_92", 95.503239584, 75.000000000, 54.770266889, 0.707106781, 0.000000000, -0.707106781, 0.000000000, -1.000000000, 0.000000000, -0.707106781, 0.000000000, -0.707106781)
		Place(asm, "Truba_nogi_zad_D20x1_L88", 95.503239584, 75.000000000, 54.770266889, 0.707106781, 0.000000000, -0.707106781, 0.000000000, -1.000000000, 0.000000000, -0.707106781, 0.000000000, -0.707106781)
		Place(asm, "Obtekatel_nogi_zad_LW-ASA", 95.503239584, 75.000000000, 54.770266889, 0.707106781, 0.000000000, -0.707106781, 0.000000000, -1.000000000, 0.000000000, -0.707106781, 0.000000000, -0.707106781)
		Place(asm, "Nakonechnik_shtoka_ASA", 88.644303807, 75.000000000, 61.629202667, 0.707106781, 0.000000000, -0.707106781, 0.000000000, -1.000000000, 0.000000000, -0.707106781, 0.000000000, -0.707106781)
		Place(asm, "Kolco_sharnira_ASA", 88.644303807, 75.000000000, 61.629202667, 0.707106781, 0.000000000, -0.707106781, 0.000000000, -1.000000000, 0.000000000, -0.707106781, 0.000000000, -0.707106781)
		Place(asm, "Shar_pyatki_ASA", 157.780613255, 75.000000000, 81.319386745, 0.000000000, 0.000000000, -1.000000000, 0.000000000, -1.000000000, 0.000000000, -1.000000000, 0.000000000, 0.000000000)
		Place(asm, "Pyatka_sharnir_ASA", 157.780613255, 75.000000000, 81.319386745, 0.000000000, 0.000000000, -1.000000000, 0.000000000, -1.000000000, 0.000000000, -1.000000000, 0.000000000, 0.000000000)
		asm.Update()
		asm.Save()
		sb.AppendLine("Сборка: шасси добавлено (выпущенное положение)")
	Catch ex As Exception
		sb.AppendLine("Сборка: ОШИБКА " & ex.Message)
	End Try
	MessageBox.Show(sb.ToString(), "VTOL ред. 7.2 — наклонное шасси")
End Sub
Function GetAsm(openIfClosed As Boolean) As AssemblyDocument
	Dim asmPath As String = System.IO.Path.Combine(folder, "VTOL_rev6_sborka.iam")
	For Each d As Document In ThisApplication.Documents
		Try
			If d.DocumentType = DocumentTypeEnum.kAssemblyDocumentObject AndAlso String.Equals(d.FullFileName, asmPath, StringComparison.OrdinalIgnoreCase) Then Return d
		Catch
		End Try
	Next
	If Not openIfClosed Then Return Nothing
	Return ThisApplication.Documents.Open(asmPath, True)
End Function
Private oldNames() As String = {"Stoyka_D14", "Lyzha_D12", "Homut_stoyki", "Homut_lyzhi", "Obtekatel_stoyki", "Obtekatel_lyzhi", "Pyatka_stoyki", "Pyatka_lyzhi", _
	"Kronshtein_shassi", "Obtekatel_shassi", "Servo_KST_shassi", "Tyaga_shassi", "Stupica_nogi", "Rychag_shassi", "Truba_nogi", "Vtulka_nogi", "Probka_amort", "Pyatka_nogi", "Amortizator_RC", "Obtekatel_nogi", "Pilon_shassi", "Nakonechnik_shtoka", "Kolco_sharnira", "Shar_pyatki", "Pyatka_sharnir"}
Sub DelGear(asm As AssemblyDocument)
	Dim del As New System.Collections.Generic.List(Of ComponentOccurrence)
	For i As Integer = 1 To asm.ComponentDefinition.Occurrences.Count
		Try
			Dim o As ComponentOccurrence = asm.ComponentDefinition.Occurrences.Item(i)
			For Each s As String In oldNames
				If o.Name.StartsWith(s) Then del.Add(o) : Exit For
			Next
		Catch
		End Try
	Next
	Dim nd As Integer = 0
	For Each o As ComponentOccurrence In del
		Try
			o.Delete() : nd += 1
		Catch ex As Exception
			sb.AppendLine("не удалено: " & ex.Message)
		End Try
	Next
	If del.Count > 0 Then sb.AppendLine("Удалено из сборки: " & nd & " из " & del.Count)
End Sub
' повторный запуск: убрать шасси из открытой сборки и закрыть его детали, чтобы их можно было пересоздать
Sub ClearAsm()
	Dim asm As AssemblyDocument = GetAsm(False)
	If asm Is Nothing Then Return
	DelGear(asm)
	asm.Update()
	asm.Save()
	Dim toClose As New System.Collections.Generic.List(Of Document)
	For Each d As Document In ThisApplication.Documents
		Try
			Dim fn As String = System.IO.Path.GetFileName(d.FullFileName)
			If d.Views.Count = 0 AndAlso System.IO.Path.GetDirectoryName(d.FullFileName).Equals(folder, StringComparison.OrdinalIgnoreCase) Then
				For Each s As String In oldNames
					If fn.StartsWith(s) Then toClose.Add(d) : Exit For
				Next
			End If
		Catch
		End Try
	Next
	Dim nc As Integer = 0
	For Each d As Document In toClose
		Try
			d.Close(True) : nc += 1
		Catch
		End Try
	Next
	sb.AppendLine("Повторный запуск: закрыто старых деталей шасси " & nc)
End Sub
Sub Place(asm As AssemblyDocument, name As String, ox As Double, oy As Double, oz As Double, x1 As Double, x2 As Double, x3 As Double, y1 As Double, y2 As Double, y3 As Double, z1 As Double, z2 As Double, z3 As Double)
	Dim tg As TransientGeometry = ThisApplication.TransientGeometry
	Dim m As Matrix = tg.CreateMatrix()
	m.SetCoordinateSystem(tg.CreatePoint(ox, oy, oz), tg.CreateVector(x1, x2, x3), tg.CreateVector(y1, y2, y3), tg.CreateVector(z1, z2, z3))
	Try
		Dim occ As ComponentOccurrence = asm.ComponentDefinition.Occurrences.Add(System.IO.Path.Combine(folder, name & ".ipt"), m)
		occ.Grounded = True
	Catch ex As Exception
		sb.AppendLine("Вставка " & name & ": ОШИБКА " & ex.Message)
	End Try
End Sub

' ---------- профили ----------
Function Interp(x As Double, xs() As Double, vs() As Double) As Double
	If x <= xs(0) Then Return vs(0)
	For i As Integer = 0 To xs.Length - 2
		If x <= xs(i + 1) Then Return vs(i) + (vs(i + 1) - vs(i)) * (x - xs(i)) / (xs(i + 1) - xs(i))
	Next
	Return vs(vs.Length - 1)
End Function
Function EllProf(cd As PartComponentDefinition, x As Double, yc As Double, zc As Double, A As Double, B As Double) As Profile
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneX(cd, x))
	Dim c As Point2d = P2(sk, x, yc, zc)
	Dim pz As Point2d = P2(sk, x, yc, zc + 10)
	Dim py As Point2d = P2(sk, x, yc + 10, zc)
	Dim tg As TransientGeometry = ThisApplication.TransientGeometry
	If B >= A Then
		sk.SketchEllipses.Add(c, tg.CreateUnitVector2d(pz.X - c.X, pz.Y - c.Y), B / 10, A / 10)
	Else
		sk.SketchEllipses.Add(c, tg.CreateUnitVector2d(py.X - c.X, py.Y - c.Y), A / 10, B / 10)
	End If
	Return sk.Profiles.AddForSolid()
End Function
' гондола шасси под мотогондолой: полуэллипс глубиной b и полушириной a на уровне низа гондолы (141,5)

' ---------- обтекатель-корыто под гондолой: эллипс, у которого на уровне низа гондолы (141,5) полуширина a, низ — zb ----------
Function UProf(cd As PartComponentDefinition, x As Double, a As Double, zb As Double) As Profile
	Dim B As Double = ZC - zb
	Dim A2 As Double = a / Math.Sqrt(1 - (10 / B) ^ 2)
	Return EllProf(cd, x, YN, ZC, A2, B)
End Function
Sub ULoft(cd As PartComponentDefinition, xl() As Double, al() As Double, zl() As Double, off As Double, op As PartFeatureOperationEnum)
	Dim oc As ObjectCollection = ThisApplication.TransientObjects.CreateObjectCollection()
	For i As Integer = 0 To xl.Length - 1 : oc.Add(UProf(cd, xl(i), al(i) - off, zl(i) + off)) : Next
	cd.Features.LoftFeatures.Add(cd.Features.LoftFeatures.CreateLoftDefinition(oc, op))
End Sub
Sub RLoft(cd As PartComponentDefinition, xl() As Double, al() As Double, hl() As Double, off As Double, op As PartFeatureOperationEnum)
	Dim oc As ObjectCollection = ThisApplication.TransientObjects.CreateObjectCollection()
	For i As Integer = 0 To xl.Length - 1 : oc.Add(EllProf(cd, xl(i), YN, PZ, al(i) - off, hl(i) - off)) : Next
	cd.Features.LoftFeatures.Add(cd.Features.LoftFeatures.CreateLoftDefinition(oc, op))
End Sub
Sub Sphere(cd As PartComponentDefinition, cx As Double, cy As Double, cz As Double, d As Double, op As PartFeatureOperationEnum)
	Dim r As Double = d / 2
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneY(cd, cy))
	Dim a As SketchArc = sk.SketchArcs.AddByThreePoints(P2(sk, cx - r, cy, cz), P2(sk, cx, cy, cz + r), P2(sk, cx + r, cy, cz))
	Dim ln As SketchLine = sk.SketchLines.AddByTwoPoints(a.EndSketchPoint, a.StartSketchPoint)
	cd.Features.RevolveFeatures.AddFull(sk.Profiles.AddForSolid(), ln, op)
End Sub
Sub PolyY(cd As PartComponentDefinition, xs() As Double, zs() As Double, y As Double, t As Double, op As PartFeatureOperationEnum)
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneY(cd, y))
	Dim ys(xs.Length - 1) As Double
	For i As Integer = 0 To xs.Length - 1 : ys(i) = y : Next
	Poly(sk, xs, ys, zs)
	Ext(cd, sk, op, t)
End Sub

' ---------- 1. кронштейн передней стойки: хомут на трубе гондолы, ложе серво, вилка (щёки y ±12,5…16,5) с упором ----------
Sub MakeBracket()
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim jn As PartFeatureOperationEnum = PartFeatureOperationEnum.kJoinOperation
	Dim ct As PartFeatureOperationEnum = PartFeatureOperationEnum.kCutOperation
	Cyl(cd, "X", 590, YN, ZT, 27, 0, 36, PartFeatureOperationEnum.kNewBodyOperation)
	Cyl(cd, "X", 590, YN, ZN, 56, 0, 40, PartFeatureOperationEnum.kIntersectOperation)
	Box(cd, 570, 612, YN - 17, YN + 17, 166, 172, jn)                 ' ложе серво
	Box(cd, 568, 573, YN - 8, YN + 8, 170, 190, jn)
	Box(cd, 608.5, 613.5, YN - 8, YN + 8, 170, 190, jn)
	Box(cd, 580, 608, YN - 16.5, YN + 16.5, 150, 160, jn)              ' перемычка к щёкам (внутри гондолы)
	For Each sg As Double In New Double() {1, -1}
		PolyY(cd, New Double() {580, 608, 626, 626, 610, 594, 594}, New Double() {158, 158, 116, 100, 90, 100, 116}, YN + sg * 14.5, 4, jn)
		Cyl(cd, "Y", PX, YN + sg * 14.5, PZ, 36, 0, 4, jn)
	Next
	PolyY(cd, stopX, stopZ, YN, 25, jn)                                  ' упор: в выпущенном положении на него ложится зуб ступицы
	Cyl(cd, "Y", PX, YN, PZ, 8.0, 0, 40, ct)                             ' ред. 7.4: Ø8 под бронзовые втулки 5×8×4 (было Ø5,2)
	Cyl(cd, "X", 590, YN, ZT, 20.2, 0, 40, ct)                           ' труба гондолы
	For Each xx As Double In New Double() {570.5, 611}
		Cyl(cd, "X", xx, YN, 179.5, 1.8, 0, 6, ct)                       ' уши серво (по оси вала)
	Next
	Cyl(cd, "Z", 580, YN, ZT, 3.2, 0, 34, ct)                            ' винт M3 насквозь через трубу
	SavePart(doc, "Kronshtein_shassi_ASA", True)
End Sub

' ---------- 2. обтекатель над ступицей (неподвижный): сектор 45°…165° вокруг оси, внутри — щёки, упор, зуб ----------
Sub MakeCap()
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim ct As PartFeatureOperationEnum = PartFeatureOperationEnum.kCutOperation
	ULoft(cd, New Double() {545, 560, 580, 600, 620, 640, 655}, New Double() {5, 15, 22, 26, 27, 27, 27}, New Double() {130, 118, 105, 95, 92, 92, 92}, 0, PartFeatureOperationEnum.kNewBodyOperation)
	NacBody(cd, 0, ct)
	PolyY(cd, New Double() {PX, 470, 470, PX}, New Double() {PZ, PZ + 140 * Math.Tan(15 * Math.PI / 180), 40, 40}, YN, 80, ct)   ' ниже луча 165°
	PolyY(cd, New Double() {PX, 720, 720, PX}, New Double() {PZ, PZ + 110, 40, 40}, YN, 80, ct)                                    ' ниже луча 45°
	Cyl(cd, "Y", PX, YN, PZ, 60, 0, 25.4, ct)                            ' зона зуба ступицы между щёк
	For Each sg As Double In New Double() {1, -1}
		PolyY(cd, New Double() {579.5, 608.5, 626.5, 626.5, 610, 593.5, 593.5}, New Double() {158.5, 158.5, 116, 100, 89.5, 100, 116}, YN + sg * 14.5, 4.6, ct)
		Cyl(cd, "Y", PX, YN + sg * 14.5, PZ, 37, 0, 4.6, ct)
	Next
	Cyl(cd, "Y", PX, YN + 20, PZ, 46, 0, 6.5, ct)                        ' рычаг
	Box(cd, 584, 640, YN + 16.8, YN + 24, 85, 160, ct)                  ' тяга
	Cyl(cd, "Y", PX, YN, PZ, 5.6, 0, 60, ct)
	Box(cd, 500, 700, YN - 45, YN + 45, ZN, 240, ct)
	SavePart(doc, "Obtekatel_shassi_nos_ASA", True)
End Sub

' ---------- 3. ступица (подвижная, УБРАНО): цапфа Ø26 (y ±12), гнездо трубы Ø25 с x 630, зуб упора, D-отверстие ----------
Sub MakeHub()
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim jn As PartFeatureOperationEnum = PartFeatureOperationEnum.kJoinOperation
	Dim ct As PartFeatureOperationEnum = PartFeatureOperationEnum.kCutOperation
	Cyl(cd, "Y", PX, YN, PZ, 26, 0, 24, PartFeatureOperationEnum.kNewBodyOperation)
	Box(cd, PX, PX + 20, YN - 12, YN + 12, PZ - 11, PZ + 11, jn)
	Cyl(cd, "X", 646.5, YN, PZ, 30, 0, 33, jn)
	PolyY(cd, tabX, tabZ, YN, 22, jn)                                     ' зуб упора
	Cyl(cd, "X", 646.5, YN, PZ, 25.2, 0, 33.02, ct)
	Cyl(cd, "Y", PX, YN, PZ, 5.1, 0, 30, ct)
	Box(cd, PX - 2.6, PX + 2.6, YN - 12, YN + 12, PZ + 2.0, PZ + 2.6, jn)    ' лыска D-вала
	Cyl(cd, "Y", 638, YN, PZ, 3.2, 0, 40, ct)                            ' ось верхнего ушка амортизатора
	SavePart(doc, "Stupica_nogi_ASA", True)
End Sub
' ---------- 4. рычаг на D-валу (за щекой), радиус r, угол ang в положении УБРАНО ----------
Sub MakeLug(name As String, cx As Double, cy As Double, cz As Double, r As Double, ang As Double)
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim jn As PartFeatureOperationEnum = PartFeatureOperationEnum.kJoinOperation
	Dim ct As PartFeatureOperationEnum = PartFeatureOperationEnum.kCutOperation
	Dim a As Double = ang * Math.PI / 180
	Dim tx As Double = cx + r * Math.Cos(a), tz As Double = cz + r * Math.Sin(a)
	Dim nx As Double = -Math.Sin(a), nz As Double = Math.Cos(a)
	Cyl(cd, "Y", cx, cy, cz, 13, 0, 4, PartFeatureOperationEnum.kNewBodyOperation)
	Cyl(cd, "Y", tx, cy, tz, 8, 0, 4, jn)
	PolyY(cd, New Double() {cx + 5 * nx, tx + 3.5 * nx, tx - 3.5 * nx, cx - 5 * nx}, New Double() {cz + 5 * nz, tz + 3.5 * nz, tz - 3.5 * nz, cz - 5 * nz}, cy, 4, jn)
	Cyl(cd, "Y", cx, cy, cz, 5.1, 0, 6, ct)
	Box(cd, cx - 2.6, cx + 2.6, cy - 2, cy + 2, cz + 2.0, cz + 2.6, jn)
	Cyl(cd, "Y", tx, cy, tz, 2.2, 0, 6, ct)
	SavePart(doc, name, True)
End Sub
' ---------- 5. втулка на конце трубы Ø25 (x 768…786) ----------
Sub MakeBush()
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Cyl(cd, "X", 775.5, YN, PZ, 22, 0, 15, PartFeatureOperationEnum.kNewBodyOperation)
	Cyl(cd, "X", 784.5, YN, PZ, 25, 0, 3, PartFeatureOperationEnum.kJoinOperation)
	Cyl(cd, "X", 777, YN, PZ, 20.3, 0, 20, PartFeatureOperationEnum.kCutOperation)
	SavePart(doc, "Vtulka_nogi_ASA", True)
End Sub
' ---------- 6. пробка-поршень на штоке (бурт Ø21,8 x 723…735, ось нижнего ушка x 730) ----------
Sub MakePlug()
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Cyl(cd, "X", 729, YN, PZ, 21.8, 0, 12, PartFeatureOperationEnum.kNewBodyOperation)
	Cyl(cd, "X", 742.5, YN, PZ, 18, 0, 15, PartFeatureOperationEnum.kJoinOperation)
	Box(cd, 722, 734, YN - 3.5, YN + 3.5, PZ - 12, PZ + 12, PartFeatureOperationEnum.kCutOperation)
	Cyl(cd, "Y", 730, YN, PZ, 3.2, 0, 30, PartFeatureOperationEnum.kCutOperation)
	SavePart(doc, "Probka_amort_ASA", True)
End Sub
' ---------- 7. наконечник штока с чашкой шаровой опоры (шар Ø16, центр XB) ----------
Sub MakeRodEnd()
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim ct As PartFeatureOperationEnum = PartFeatureOperationEnum.kCutOperation
	Cyl(cd, "X", XB - 23, YN, PZ, 24, 0, 20, PartFeatureOperationEnum.kNewBodyOperation)
	Cyl(cd, "X", XB - 6.5, YN, PZ, 26, 0, 13, PartFeatureOperationEnum.kJoinOperation)
	Cyl(cd, "X", XB - 23, YN, PZ, 20.2, 0, 20.02, ct)
	Sphere(cd, XB, YN, PZ, 16.4, ct)
	For Each sg As Double In New Double() {1, -1}
		Cyl(cd, "X", XB - 4, YN + sg * 10.5, PZ, 1.8, 0, 8.02, ct)
	Next
	SavePart(doc, "Nakonechnik_shtoka_ASA", True)
End Sub
' ---------- 8. кольцо, удерживающее шар (2 винта M2 в чашку) ----------
Sub MakeRing()
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim ct As PartFeatureOperationEnum = PartFeatureOperationEnum.kCutOperation
	Cyl(cd, "X", XB + 1.5, YN, PZ, 26, 0, 3, PartFeatureOperationEnum.kNewBodyOperation)
	Sphere(cd, XB, YN, PZ, 16.4, ct)
	Cyl(cd, "X", XB + 1.5, YN, PZ, 14, 0, 4, ct)
	For Each sg As Double In New Double() {1, -1}
		Cyl(cd, "X", XB + 1.5, YN + sg * 10.5, PZ, 2.2, 0, 4, ct)
	Next
	SavePart(doc, "Kolco_sharnira_ASA", True)
End Sub
' ---------- 9. шаровой палец пятки: шар Ø16 + шейка Ø8 (в пятку на винт M3) ----------
Sub MakeBall()
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Sphere(cd, XB, YN, PZ, 16, PartFeatureOperationEnum.kNewBodyOperation)
	Cyl(cd, "X", XB + 10.5, YN, PZ, 8, 0, 13, PartFeatureOperationEnum.kJoinOperation)
	Cyl(cd, "X", XB + 14, YN, PZ, 2.5, 0, 6.02, PartFeatureOperationEnum.kCutOperation)
	SavePart(doc, "Shar_pyatki_ASA", True)
End Sub
' ---------- 10. пятка Ø60 (подошва — резина 3 мм на клей), подошва на XB + 22 ----------
Sub MakePad()
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim ct As PartFeatureOperationEnum = PartFeatureOperationEnum.kCutOperation
	Cyl(cd, "X", XB + 19, YN, PZ, 60, 0, 6, PartFeatureOperationEnum.kNewBodyOperation)
	Cyl(cd, "X", XB + 14, YN, PZ, 20, 0, 4, PartFeatureOperationEnum.kJoinOperation)
	Cyl(cd, "X", XB + 16.5, YN, PZ, 8.2, 0, 9.02, ct)
	Cyl(cd, "X", XB + 19, YN, PZ, 3.4, 0, 6.02, ct)
	SavePart(doc, "Pyatka_sharnir_ASA", True)
End Sub
' ---------- 11. обтекатель-корыто передней стойки (подвижный, сверху открыт, торцы с отверстиями под трубу/шток) ----------
Sub MakeFairF()
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim jn As PartFeatureOperationEnum = PartFeatureOperationEnum.kJoinOperation
	Dim ct As PartFeatureOperationEnum = PartFeatureOperationEnum.kCutOperation
	Dim xl() As Double = {664, 680, 700, 740, 800, 850, 880}, al() As Double = {15, 21, 24, 25, 25, 24, 22}, zl() As Double = {93, 90, 88, 87, 86, 86, 87}
	ULoft(cd, xl, al, zl, 0, PartFeatureOperationEnum.kNewBodyOperation)
	ULoft(cd, xl, al, zl, 1.6, ct)
	For Each xr As Double In New Double() {665.5, 720, 830, 878.5}
		Dim pr As Profile = UProf(cd, xr, Interp(xr, xl, al) - 0.8, Interp(xr, xl, zl) + 0.8)
		Dim ed As ExtrudeDefinition = cd.Features.ExtrudeFeatures.CreateExtrudeDefinition(pr, jn)
		ed.SetDistanceExtent(0.3, PartFeatureExtentDirectionEnum.kSymmetricExtentDirection)
		cd.Features.ExtrudeFeatures.Add(ed)
	Next
	Cyl(cd, "X", 705, YN, PZ, 25.4, 0, 82, ct)                          ' труба Ø25 (торец и ребро)
	Cyl(cd, "X", 860, YN, PZ, 28, 0, 62, ct)                            ' шток и наконечник ходят свободно
	NacBody(cd, -1, ct)
	Box(cd, 600, 1000, YN - 45, YN + 45, ZN, 240, ct)                   ' остатки эллипса над гондолой
	SavePart(doc, "Obtekatel_nogi_pered_LW-ASA", True)
End Sub
' ---------- 12. обтекатель задней стойки (замкнутый эллипс вокруг стойки; в осях передней, ставится с разворотом) ----------
Sub MakeFairR()
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim jn As PartFeatureOperationEnum = PartFeatureOperationEnum.kJoinOperation
	Dim ct As PartFeatureOperationEnum = PartFeatureOperationEnum.kCutOperation
	Dim xl() As Double = {664, 680, 720, 770, 812}, al() As Double = {15, 20, 21, 20, 18}, hl() As Double = {15, 20, 21, 20, 18}
	RLoft(cd, xl, al, hl, 0, PartFeatureOperationEnum.kNewBodyOperation)
	RLoft(cd, xl, al, hl, 1.6, ct)
	For Each xr As Double In New Double() {665.5, 720, 810.5}
		Dim ed As ExtrudeDefinition = cd.Features.ExtrudeFeatures.CreateExtrudeDefinition(EllProf(cd, xr, YN, PZ, Interp(xr, xl, al) - 0.8, Interp(xr, xl, hl) - 0.8), jn)
		ed.SetDistanceExtent(0.3, PartFeatureExtentDirectionEnum.kSymmetricExtentDirection)
		cd.Features.ExtrudeFeatures.Add(ed)
	Next
	Cyl(cd, "X", 705, YN, PZ, 25.4, 0, 82, ct)
	Cyl(cd, "X", 800, YN, PZ, 28, 0, 30, ct)
	SavePart(doc, "Obtekatel_nogi_zad_LW-ASA", True)
End Sub
' ---------- 13. пилон задней стойки: хомут на балке, стенка 12 мм с окном серво, перемычка, щёки, упор ----------
Sub MakePylon()
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim jn As PartFeatureOperationEnum = PartFeatureOperationEnum.kJoinOperation
	Dim ct As PartFeatureOperationEnum = PartFeatureOperationEnum.kCutOperation
	Cyl(cd, "X", 1290, 0, 160, 37, 0, 56, PartFeatureOperationEnum.kNewBodyOperation)
	PolyY(cd, New Double() {1266, 1318, 1318, 1345, 1345, 1284, 1266}, New Double() {148, 148, 118, 118, 74, 74, 120}, 0, 12, jn)
	Box(cd, 1290, 1330, -16.5, 16.5, 70, 78, jn)
	For Each sg As Double In New Double() {1, -1}
		PolyY(cd, New Double() {1294, 1326, 1326, 1318, 1302, 1294}, New Double() {78, 78, 46, 26, 26, 46}, sg * 14.5, 4, jn)
		Cyl(cd, "Y", PRX, sg * 14.5, PRZ, 36, 0, 4, jn)
	Next
	PolyY(cd, stopRX, stopRZ, 0, 25, jn)
	Box(cd, 1300, 1336.5, -7, 7, 92, 108, ct)                            ' окно серво
	For Each xx As Double In New Double() {1298.2, 1338.3}
		Cyl(cd, "Y", xx, 0, 100, 1.8, 0, 14, ct)
	Next
	Cyl(cd, "Y", PRX, 0, PRZ, 8.0, 0, 40, ct)   ' ред. 7.4: Ø8 под бронзовые втулки 5×8×4
	Cyl(cd, "X", 1290, 0, 160, 25.2, 0, 56.02, ct)
	Cyl(cd, "Z", 1270, 0, 175, 3.2, 0, 14, ct)
	Cyl(cd, "Y", 1306, 15.5, 160, 6, 0, 8, ct)   ' ред. 7.5: провод серво шасси в балку — сбоку справа (нейтральная ось), в балке сверлить Ø6 по отверстию
	SavePart(doc, "Pilon_shassi_zad_ASA", True)
End Sub
' ---------- покупные (макеты для сборки) ----------
Sub Tube(name As String, cx As Double, cy As Double, cz As Double, D As Double, Di As Double, L As Double)
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Cyl(cd, "X", cx, cy, cz, D, Di, L, PartFeatureOperationEnum.kNewBodyOperation)
	SavePart(doc, name, False)
End Sub
Sub MakeShock()
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Cyl(cd, "X", 679, YN, PZ, 16, 0, 78, PartFeatureOperationEnum.kNewBodyOperation)
	Box(cd, 635, 640, YN - 2.5, YN + 2.5, PZ - 4, PZ + 4, PartFeatureOperationEnum.kJoinOperation)
	Box(cd, 718, 733, YN - 2.5, YN + 2.5, PZ - 4, PZ + 4, PartFeatureOperationEnum.kJoinOperation)
	SavePart(doc, "Amortizator_RC_92", False)
End Sub
Sub MakeServo(name As String, x0 As Double, x1 As Double, yc As Double, sx As Double, sz As Double, side As Double, hx As Double, hz As Double)
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Box(cd, x0, x1, yc - 16.25, yc + 16.25, sz - 7.5, sz + 7.5, PartFeatureOperationEnum.kNewBodyOperation)
	Cyl(cd, "Y", sx, yc + side * 17.25, sz, 6, 0, 2, PartFeatureOperationEnum.kJoinOperation)
	Cyl(cd, "Y", sx, yc + side * 19.25, sz, 9, 0, 2, PartFeatureOperationEnum.kJoinOperation)
	Cyl(cd, "Y", hx, yc + side * 19.25, hz, 6, 0, 2, PartFeatureOperationEnum.kJoinOperation)
	Dim L As Double = Math.Sqrt((hx - sx) ^ 2 + (hz - sz) ^ 2), nx As Double = -(hz - sz) / L * 2.5, nz As Double = (hx - sx) / L * 2.5
	PolyY(cd, New Double() {sx + nx, hx + nx, hx - nx, sx - nx}, New Double() {sz + nz, hz + nz, hz - nz, sz - nz}, yc + side * 19.25, 2, PartFeatureOperationEnum.kJoinOperation)
	SavePart(doc, name, False)
End Sub
Sub MakeRod(name As String, x1 As Double, z1 As Double, x2 As Double, z2 As Double, y As Double)
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim L As Double = Math.Sqrt((x2 - x1) ^ 2 + (z2 - z1) ^ 2), nx As Double = -(z2 - z1) / L, nz As Double = (x2 - x1) / L
	PolyY(cd, New Double() {x1 + nx, x2 + nx, x2 - nx, x1 - nx}, New Double() {z1 + nz, z2 + nz, z2 - nz, z1 - nz}, y, 2, PartFeatureOperationEnum.kNewBodyOperation)
	SavePart(doc, name, False)
End Sub
' ---------- прорези в Г2: щёки вилки (y ±12…17) и тяга (y +17…24); старая прорезь ред. 7.1 удаляется ----------
Sub SlotG2()
	Dim p As String = System.IO.Path.Combine(folder, "G2_gondola_sred_LW-ASA.ipt")
	Dim doc As PartDocument = ThisApplication.Documents.Open(p, False)
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim has As Boolean = False
	Dim del As New System.Collections.Generic.List(Of PartFeature)
	For Each f As PartFeature In cd.Features
		If f.Name = "Prorez_tyagi_shassi" Then del.Add(f)
		If f.Name = "Prorez_shassi_v2a" Then has = True
	Next
	For Each f As PartFeature In del
		Try
			f.Delete(False, True, True)
		Catch ex As Exception
			sb.AppendLine("G2: старая прорезь не удалена: " & ex.Message)
		End Try
	Next
	If Not has Then
		Box(cd, 584, 632, YN + 12, YN + 24, 135, 156, PartFeatureOperationEnum.kCutOperation)
		cd.Features.ExtrudeFeatures.Item(cd.Features.ExtrudeFeatures.Count).Name = "Prorez_shassi_v2a"
		Box(cd, 584, 632, YN - 17, YN - 12, 135, 156, PartFeatureOperationEnum.kCutOperation)
		cd.Features.ExtrudeFeatures.Item(cd.Features.ExtrudeFeatures.Count).Name = "Prorez_shassi_v2b"
	End If
	doc.Save()
	ExportStl(doc, System.IO.Path.Combine(stlFolder, "G2_gondola_sred_LW-ASA.stl"))
	sb.AppendLine("G2: прорези под щёки и тягу шасси + STL")
End Sub
Sub NacBody(cd As PartComponentDefinition, rOff As Double, op As PartFeatureOperationEnum)
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneY(cd, YN))
	Dim oc As ObjectCollection = ThisApplication.TransientObjects.CreateObjectCollection()
	Dim r As Double = 35 - rOff, r2 As Double = 30 - rOff
	For k As Integer = 0 To 8
		Dim t As Double = k / 8 * Math.PI / 2
		oc.Add(P2(sk, 350 - r * Math.Cos(t), YN, ZN + r * Math.Sin(t)))
	Next
	Dim sp As SketchSpline = sk.SketchSplines.Add(oc)
	Dim l0 As SketchLine = sk.SketchLines.AddByTwoPoints(sp.EndSketchPoint, P2(sk, 470, YN, ZN + r))
	Dim l0b As SketchLine = sk.SketchLines.AddByTwoPoints(l0.EndSketchPoint, P2(sk, 545, YN, ZN + r2))
	Dim l1 As SketchLine = sk.SketchLines.AddByTwoPoints(l0b.EndSketchPoint, P2(sk, 1004, YN, ZN + r2))
	Dim l2 As SketchLine = sk.SketchLines.AddByTwoPoints(l1.EndSketchPoint, P2(sk, 1034, YN, ZN + Math.Max(1, 8 - rOff)))
	Dim l3 As SketchLine = sk.SketchLines.AddByTwoPoints(l2.EndSketchPoint, P2(sk, 1034, YN, ZN))
	Dim ax As SketchLine = sk.SketchLines.AddByTwoPoints(l3.EndSketchPoint, sp.StartSketchPoint)
	cd.Features.RevolveFeatures.AddFull(sk.Profiles.AddForSolid(), ax, op)
End Sub
Sub Cyl(cd As PartComponentDefinition, axis As String, cx As Double, cy As Double, cz As Double, dOut As Double, dIn As Double, L As Double, op As PartFeatureOperationEnum)
	Dim sk As PlanarSketch
	If axis = "X" Then
		sk = cd.Sketches.Add(PlaneX(cd, cx))
	ElseIf axis = "Y" Then
		sk = cd.Sketches.Add(PlaneY(cd, cy))
	Else
		sk = cd.Sketches.Add(PlaneZ(cd, cz))
	End If
	sk.SketchCircles.AddByCenterRadius(P2(sk, cx, cy, cz), dOut / 20)
	If dIn > 0 Then sk.SketchCircles.AddByCenterRadius(P2(sk, cx, cy, cz), dIn / 20)
	Ext(cd, sk, op, L)
End Sub
Sub Box(cd As PartComponentDefinition, x0 As Double, x1 As Double, y0 As Double, y1 As Double, z0 As Double, z1 As Double, op As PartFeatureOperationEnum)
	Dim zc As Double = (z0 + z1) / 2
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneZ(cd, zc))
	sk.SketchLines.AddAsTwoPointRectangle(P2(sk, x0, y0, zc), P2(sk, x1, y1, zc))
	Ext(cd, sk, op, z1 - z0)
End Sub
Sub Safe(nm As String, a As Action)
	Try
		a()
	Catch ex As Exception
		sb.AppendLine(nm & ": ОШИБКА " & ex.Message)
	End Try
End Sub
Function NewPart() As PartDocument
	Dim t As String = ThisApplication.FileManager.GetTemplateFile(DocumentTypeEnum.kPartDocumentObject, SystemOfMeasureEnum.kMetricSystemOfMeasure)
	Return ThisApplication.Documents.Add(DocumentTypeEnum.kPartDocumentObject, t, False)
End Function
Function SavePart(doc As PartDocument, name As String, stl As Boolean) As String
	Dim p As String = System.IO.Path.Combine(folder, name & ".ipt")
	If System.IO.File.Exists(p) Then System.IO.File.Delete(p)
	doc.SaveAs(p, False)
	Dim msg As String = name & ": OK"
	If stl Then
		Try
			ExportStl(doc, System.IO.Path.Combine(stlFolder, name & ".stl"))
			msg &= " + STL"
		Catch ex As Exception
			msg &= " (STL: " & ex.Message & ")"
		End Try
	End If
	doc.Close(True)
	sb.AppendLine(msg)

	Return p
End Function
Sub ExportStl(doc As PartDocument, path As String)
	Dim ad As TranslatorAddIn = ThisApplication.ApplicationAddIns.ItemById("{533E9A98-FC3B-11D4-8E7E-0010B541CD80}")
	Dim ctx As TranslationContext = ThisApplication.TransientObjects.CreateTranslationContext()
	ctx.Type = IOMechanismEnum.kFileBrowseIOMechanism
	Dim opt As NameValueMap = ThisApplication.TransientObjects.CreateNameValueMap()
	If ad.HasSaveCopyAsOptions(doc, ctx, opt) Then
		opt.Value("ExportUnits") = 5          ' мм
		opt.Value("Resolution") = 0           ' высокое
		opt.Value("OutputFileType") = 0       ' двоичный
		opt.Value("ExportFileStructure") = 0  ' один файл
	End If
	Dim dm As DataMedium = ThisApplication.TransientObjects.CreateDataMedium()
	If System.IO.File.Exists(path) Then System.IO.File.Delete(path)
	dm.FileName = path
	ad.SaveCopyAs(doc, ctx, opt, dm)
End Sub
Function PlaneX(cd As PartComponentDefinition, x As Double) As WorkPlane
	Dim wp As WorkPlane = cd.WorkPlanes.AddByPlaneAndOffset(cd.WorkPlanes.Item(1), x / 10)
	wp.Visible = False
	Return wp
End Function
Function PlaneY(cd As PartComponentDefinition, y As Double) As WorkPlane
	If Math.Abs(y) < 0.001 Then Return cd.WorkPlanes.Item(2)
	Dim wp As WorkPlane = cd.WorkPlanes.AddByPlaneAndOffset(cd.WorkPlanes.Item(2), y / 10)
	wp.Visible = False
	Return wp
End Function
Function PlaneZ(cd As PartComponentDefinition, z As Double) As WorkPlane
	If Math.Abs(z) < 0.001 Then Return cd.WorkPlanes.Item(3)
	Dim wp As WorkPlane = cd.WorkPlanes.AddByPlaneAndOffset(cd.WorkPlanes.Item(3), z / 10)
	wp.Visible = False
	Return wp
End Function
Function P2(sk As PlanarSketch, x As Double, y As Double, z As Double) As Point2d
	Return sk.ModelToSketchSpace(ThisApplication.TransientGeometry.CreatePoint(x / 10, y / 10, z / 10))
End Function
' замкнутый многоугольник по точкам модели (x(i), y(i), z(i))
Sub Poly(sk As PlanarSketch, xs() As Double, ys() As Double, zs() As Double)
	Dim first As SketchLine = Nothing, prev As SketchLine = Nothing
	Dim n As Integer = xs.Length
	For i As Integer = 0 To n - 1
		Dim j As Integer = (i + 1) Mod n
		Dim ln As SketchLine
		If prev Is Nothing Then
			ln = sk.SketchLines.AddByTwoPoints(P2(sk, xs(i), ys(i), zs(i)), P2(sk, xs(j), ys(j), zs(j)))
			first = ln
		ElseIf j = 0 Then
			ln = sk.SketchLines.AddByTwoPoints(prev.EndSketchPoint, first.StartSketchPoint)
		Else
			ln = sk.SketchLines.AddByTwoPoints(prev.EndSketchPoint, P2(sk, xs(j), ys(j), zs(j)))
		End If
		prev = ln
	Next
End Sub
' восьмиугольник сечения x (смещение d) в эскизе на плоскости x = xp
Sub Ext(cd As PartComponentDefinition, sk As PlanarSketch, op As PartFeatureOperationEnum, totalMm As Double)
	Dim ed As ExtrudeDefinition = cd.Features.ExtrudeFeatures.CreateExtrudeDefinition(sk.Profiles.AddForSolid(), op)
	ed.SetDistanceExtent(totalMm / 10, PartFeatureExtentDirectionEnum.kSymmetricExtentDirection)
	cd.Features.ExtrudeFeatures.Add(ed)
End Sub
End Class
