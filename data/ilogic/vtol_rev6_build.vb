' VTOL tilt-tri, ред. 6.5 (ред. 7.5, 14.11.2026: окна проводов в S4 и S5) — восьмигранная гондола с оживальным носом.
' Каждая печатная деталь — отдельный .ipt + отдельный STL (мм) в папке Документы\VTOL_rev6\STL.
' x — от носка назад, y — вправо, z — вверх (z = 0 — днище). Размеры в мм.
Class ThisRule
Private sb As New System.Text.StringBuilder
Private folder As String
Private stlFolder As String
Private files As New System.Collections.Generic.List(Of String)
Private skinT() As Double = {2.0, 2.0, 2.0, 2.0, 2.0}   ' ред. 6.4: стенки 2,0 мм (было 1,0…1,5)

Sub Main()
	folder = System.IO.Path.Combine(System.Environment.GetFolderPath(System.Environment.SpecialFolder.DesktopDirectory), "VTOL", "1_Model")
	stlFolder = System.IO.Path.Combine(folder, "STL")
	System.IO.Directory.CreateDirectory(stlFolder)
	' секции: S1 разделена на съёмный носовой обтекатель S1a (3…120) и S1b (120…219)
	Safe("S1a", Sub() MakeSection(0, "S1a_nos_obtekatel_LW-ASA", 3, 120, 2.0, ""))
	Safe("S1b", Sub() MakeSection(1, "S1b_nos_LW-ASA", 120, 219, 2.0, ""))
	Safe("S2", Sub() MakeSection(2, "S2_LW-ASA", 221, 449, 2.0, ""))
	Safe("S3", Sub() MakeSection(3, "S3_LW-ASA", 451, 679, 2.0, ""))
	Safe("S4", Sub() MakeSection(4, "S4_silovaya_ASA", 681, 929, 2.0, ""))
	Safe("S5", Sub() MakeSection(5, "S5_hvost_LW-ASA", 931, 1144, 2.0, ""))
	' крышки люков — тот же корпус, пересечённый с вырезом люка
	Safe("L0", Sub() MakeSection(2, "L0_lyuk_verh_ASA", 221, 449, 2.0, "L0"))   ' ред. 6.4
	Safe("L1", Sub() MakeSection(3, "L1_lyuk_verh_ASA", 451, 679, 2.0, "L1"))
	Safe("L2", Sub() MakeSection(4, "L2_lyuk_U_ASA", 681, 929, 2.0, "L2"))
	Safe("L3", Sub() MakeCoverL3())
	Dim fx() As Double = {220, 450, 680, 930}
	For n As Integer = 1 To 4
		Dim nn As Integer = n
		Safe("Sh" & n, Sub() MakeFrame(nn, fx(nn - 1)))
	Next
	Safe("Sh5", Sub() MakeCap())
	Dim tubes(,) As Object = { _
		{"Shtyk_D25x1.5_L1200", "Y", 796.0, 0.0, 175.0, 25.0, 1.5, 1200.0}, _
		{"Gilza_D27x1_L710_prav", "Y", 796.0, 445.0, 175.0, 27.0, 1.0, 710.0}, _
		{"Gilza_D27x1_L710_lev", "Y", 796.0, -445.0, 175.0, 27.0, 1.0, 710.0}, _
		{"Lonzheron_D20x1_L835_prav", "Y", 796.0, 1022.5, 175.0, 20.0, 1.0, 835.0}, _
		{"Lonzheron_D20x1_L835_lev", "Y", 796.0, -1022.5, 175.0, 20.0, 1.0, 835.0}, _
		{"Balka_D25x1.5_L874", "X", 1249.0, 0.0, 160.0, 25.0, 1.5, 874.0}, _
		{"Shtift_D10_L100_prav", "Y", 915.0, 78.0, 182.0, 10.0, 0.0, 100.0}, _
		{"Shtift_D10_L100_lev", "Y", 915.0, -78.0, 182.0, 10.0, 0.0, 100.0}}
	' ред. 6.5: штифты крыла Ø10 L100 (было L60 по центру — до крыла не доставал): y 28…128 —
	'  20 мм в бобышке S4 (до y 48), зазор до корня y 92, 36 мм в гнезде Z1 (гнездо до y 155)
	For k As Integer = 0 To tubes.GetLength(0) - 1
		Try
			files.Add(MakeTube(CStr(tubes(k, 0)), CStr(tubes(k, 1)), CDbl(tubes(k, 2)), CDbl(tubes(k, 3)), CDbl(tubes(k, 4)), CDbl(tubes(k, 5)), CDbl(tubes(k, 6)), CDbl(tubes(k, 7))))
		Catch ex As Exception
			sb.AppendLine(CStr(tubes(k, 0)) & ": ОШИБКА " & ex.Message)
		End Try
	Next
	For Each s As Integer In New Integer() {1, -1}
		Try
			files.Add(MakeWing(s))
		Catch ex As Exception
			sb.AppendLine("Konsol " & s & ": ОШИБКА " & ex.Message)
		End Try
	Next
	Try
		Dim tf As String = ThisApplication.FileManager.GetTemplateFile(DocumentTypeEnum.kAssemblyDocumentObject, SystemOfMeasureEnum.kMetricSystemOfMeasure)
		Dim asm As AssemblyDocument = ThisApplication.Documents.Add(DocumentTypeEnum.kAssemblyDocumentObject, tf, True)
		Dim m As Matrix = ThisApplication.TransientGeometry.CreateMatrix()
		For Each f As String In files
			Dim occ As ComponentOccurrence = asm.ComponentDefinition.Occurrences.Add(f, m)
			occ.Grounded = True
		Next
		Dim ap As String = System.IO.Path.Combine(folder, "VTOL_rev6_sborka.iam")
		If System.IO.File.Exists(ap) Then System.IO.File.Delete(ap)
		asm.SaveAs(ap, False)
		ThisApplication.ActiveView.Fit()
		sb.AppendLine("Сборка: OK")
	Catch ex As Exception
		sb.AppendLine("Сборка: ОШИБКА " & ex.Message)
	End Try
	MessageBox.Show(sb.ToString() & vbCrLf & "Папка: " & folder, "VTOL ред. 6.5")
End Sub

Sub Safe(nm As String, a As Action)
	Try
		a()
	Catch ex As Exception
		sb.AppendLine(nm & ": ОШИБКА " & ex.Message)
	End Try
End Sub

' ---------- обводы гондолы, ред. 6 (как geom.py) ----------
Function Bl(t As Double) As Double
	t = Math.Min(Math.Max(t, 0), 1)
	Return (1 - Math.Cos(Math.PI * t)) / 2
End Function
Function HalfW(x As Double) As Double
	If x <= 380 Then Return 90 * Math.Sqrt(Math.Max(0, 1 - (1 - x / 380) ^ 2))
	If x <= 950 Then Return 90
	Return 90 - 70 * Bl((x - 950) / 200)
End Function
Function TopZ(x As Double) As Double
	If x <= 420 Then Return 70 + 120 * Math.Sqrt(Math.Max(0, 1 - (1 - x / 420) ^ 2))
	If x <= 950 Then Return 190
	Return 190 - 15 * Bl((x - 950) / 200)
End Function
Function BotZ(x As Double) As Double
	If x <= 300 Then Return 70 - 70 * Math.Sqrt(Math.Max(0, 1 - (1 - x / 300) ^ 2))
	If x <= 950 Then Return 0
	Return 145 * Bl((x - 950) / 200)
End Function
Function Cham(x As Double) As Double
	Dim w As Double = HalfW(x), h As Double = TopZ(x) - BotZ(x)
	Dim reg As Double = 0.293 * Math.Min(2 * w, h)
	Dim ch As Double = 30
	If x < 420 Then ch = 30 + 25 * (1 - x / 420) ^ 2
	Return Math.Min(reg, ch)
End Function
' 8 вершин сечения, смещённого внутрь на d (d < 0 — наружу): y(i), z(i)
Sub Octa(x As Double, d As Double, ByRef ys() As Double, ByRef zs() As Double)
	Dim w As Double = HalfW(x) - d, zb As Double = BotZ(x) + d, zt As Double = TopZ(x) - d
	Dim c As Double = Math.Max(0, Cham(x) - d * (2 - Math.Sqrt(2)))
	ys = New Double() {w - c, w, w, w - c, -(w - c), -w, -w, -(w - c)}
	zs = New Double() {zb, zb + c, zt - c, zt, zt, zt - c, zb + c, zb}
End Sub

' ---------- служебные ----------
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
	files.Add(p)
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
Sub AddOcta(sk As PlanarSketch, xp As Double, xGeom As Double, d As Double)
	Dim ys() As Double = Nothing, zs() As Double = Nothing
	Octa(xGeom, d, ys, zs)
	Dim xs(7) As Double
	For i As Integer = 0 To 7 : xs(i) = xp : Next
	Poly(sk, xs, ys, zs)
End Sub
Sub Ext(cd As PartComponentDefinition, sk As PlanarSketch, op As PartFeatureOperationEnum, totalMm As Double)
	Dim ed As ExtrudeDefinition = cd.Features.ExtrudeFeatures.CreateExtrudeDefinition(sk.Profiles.AddForSolid(), op)
	ed.SetDistanceExtent(totalMm / 10, PartFeatureExtentDirectionEnum.kSymmetricExtentDirection)
	cd.Features.ExtrudeFeatures.Add(ed)
End Sub
' лофт по восьмиугольникам смещения d от xa до xb (n шагов)
Sub OctaLoft(cd As PartComponentDefinition, xa As Double, xb As Double, d As Double, n As Integer, op As PartFeatureOperationEnum, quad As Boolean)
	Dim oc As ObjectCollection = ThisApplication.TransientObjects.CreateObjectCollection()
	For k As Integer = 0 To n
		Dim u As Double = k / n
		Dim x As Double = If(quad, xa + (xb - xa) * u * u, xa + (xb - xa) * u)
		Dim sk As PlanarSketch = cd.Sketches.Add(PlaneX(cd, x))
		AddOcta(sk, x, x, d)
		oc.Add(sk.Profiles.AddForSolid())
	Next
	Dim ld As LoftDefinition = cd.Features.LoftFeatures.CreateLoftDefinition(oc, op)
	cd.Features.LoftFeatures.Add(ld)
End Sub

' ---------- секции корпуса ----------
' hatch = "" — секция с вырезанными люками; "L0"/"L1"/"L2"/"L3" — крышка люка (пересечение)
Sub MakeSection(idx As Integer, name As String, x0 As Double, x1 As Double, th As Double, hatch As String)
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim n As Integer = Math.Max(4, CInt((x1 - x0) / 25))
	If idx = 0 Then n = 12
	If idx = 5 Then n = 30
	OctaLoft(cd, x0, x1, 0, n, PartFeatureOperationEnum.kNewBodyOperation, idx = 0)
	' оболочка: снимаются только торцевые грани (нормаль вдоль x на x0 / x1); носок S1a остаётся закрытым
	Dim fc As FaceCollection = ThisApplication.TransientObjects.CreateFaceCollection()
	For Each f As Face In cd.SurfaceBodies.Item(1).Faces
		If f.SurfaceType = SurfaceTypeEnum.kPlaneSurface Then
			Dim pl As Plane = f.Geometry
			If Math.Abs(pl.Normal.X) > 0.99 Then
				Dim fxm As Double = f.PointOnFace.X * 10
				If Math.Abs(fxm - x1) < 0.5 OrElse (idx > 0 AndAlso Math.Abs(fxm - x0) < 0.5) Then fc.Add(f)
			End If
		End If
	Next
	Dim shd As ShellDefinition = cd.Features.ShellFeatures.CreateShellDefinition(fc, th / 10, ShellDirectionEnum.kInsideShellDirection)
	cd.Features.ShellFeatures.Add(shd)
	Dim cutOp As PartFeatureOperationEnum = If(hatch = "", PartFeatureOperationEnum.kCutOperation, PartFeatureOperationEnum.kIntersectOperation)
	Select Case idx
		Case 0  ' S1a: гильза и трубка Пито Ø6, окно камеры Ø26, задний фланец стыка с S1b
			Dim sv As PlanarSketch = cd.Sketches.Add(PlaneX(cd, 21.5))
			sv.SketchCircles.AddByCenterRadius(P2(sv, 21.5, 0, 70), 0.6)
			Ext(cd, sv, PartFeatureOperationEnum.kJoinOperation, 37)
			Dim sp As PlanarSketch = cd.Sketches.Add(PlaneX(cd, 3))
			sp.SketchCircles.AddByCenterRadius(P2(sp, 3, 0, 70), 0.3)
			Ext(cd, sp, PartFeatureOperationEnum.kCutOperation, 60)
			Dim sc As PlanarSketch = cd.Sketches.Add(cd.WorkPlanes.Item(3))
			sc.SketchCircles.AddByCenterRadius(P2(sc, 90, 0, 0), 1.3)
			Ext(cd, sc, PartFeatureOperationEnum.kCutOperation, 80)
			Flange(cd, 115, 120, th, 3.2)
		Case 1  ' S1b: передний фланец под 4 термовставки M3 (Ø4,1)
			Flange(cd, 120, 125, th, 4.1)
		Case 2  ' ред. 6.4: S2 — люк Л0 сверху 340…440 (проём 130) для передней АКБ; 2 отверстия Ø3,4 под винты M3×30 ложемента (x 396, z 8)
			If hatch = "" Then
				Dim sa As PlanarSketch = cd.Sketches.Add(cd.WorkPlanes.Item(2))
				sa.SketchCircles.AddByCenterRadius(P2(sa, 396, 0, 8), 0.17)
				Ext(cd, sa, PartFeatureOperationEnum.kCutOperation, 200)
			End If
			If hatch = "" Or hatch = "L0" Then
				Dim s0 As PlanarSketch = cd.Sketches.Add(PlaneZ(cd, 190))
				s0.SketchLines.AddAsTwoPointRectangle(P2(s0, 340, -65, 190), P2(s0, 440, 65, 190))
				Ext(cd, s0, cutOp, 20)
			End If
			If hatch = "L0" Then
				' ред. 6.5: спереди 2 винта M3 (x 343,5, y ±40) во вставки рамки; сзади 2 язычка под обшивку S2 (x 440…443,5, до полки Ш2)
				TopHoles(cd, New Double() {343.5})
				For Each yr As Double() In New Double()() {New Double() {-46, -22}, New Double() {22, 46}}
					BoxJ(cd, 437, 440, yr(0), yr(1), 186.5, 188.5)
					BoxJ(cd, 439.4, 443.5, yr(0), yr(1), 186.5, 187.9)
				Next
			End If
		Case 3  ' S3: люк Л1 сверху 460…640, верх + верхние скосы, проём 130
			If hatch = "" Or hatch = "L1" Then
				Dim s1 As PlanarSketch = cd.Sketches.Add(PlaneZ(cd, 190))
				s1.SketchLines.AddAsTwoPointRectangle(P2(s1, 460, -65, 190), P2(s1, 640, 65, 190))
				Ext(cd, s1, cutOp, 20)
			End If
			If hatch = "L1" Then TopHoles(cd, New Double() {464, 636})   ' ред. 6.5: 4 винта M3 во вставки рамки
		Case 4  ' S4: бобышка + обрезка по обводу, отверстия; люк Л2 U-образный 688…922, проём 176
			If hatch = "" Then
				S4Extras(cd)
				' ред. 7.5: ввод проводов крыла — продолговатое окно 34 × 18 (x 721…755, z 161…179; было Ø18): при снятии крыла
				'  разъёмы XT90 и MPX консоли выходят через окно. Окно целиком за отверстием Ø33 корневой нервюры.
				For Each xc As Double In New Double() {730, 746}
					Dim sw As PlanarSketch = cd.Sketches.Add(cd.WorkPlanes.Item(2))
					sw.SketchCircles.AddByCenterRadius(P2(sw, xc, 0, 170), 0.9)
					Ext(cd, sw, PartFeatureOperationEnum.kCutOperation, 200)
				Next
				Dim swr As PlanarSketch = cd.Sketches.Add(cd.WorkPlanes.Item(2))
				swr.SketchLines.AddAsTwoPointRectangle(P2(swr, 730, 0, 161), P2(swr, 746, 0, 179))
				Ext(cd, swr, PartFeatureOperationEnum.kCutOperation, 200)
			End If
			If hatch = "" Or hatch = "L2" Then
				Dim s2 As PlanarSketch = cd.Sketches.Add(cd.WorkPlanes.Item(3))
				s2.SketchLines.AddAsTwoPointRectangle(P2(s2, 688, -88, 0), P2(s2, 922, 88, 0))
				Ext(cd, s2, cutOp, 64)
			End If
			If hatch = "L2" Then ChamHoles(cd, New Double() {725, 805, 885}, 84)   ' ред. 6.5: 6 винтов M3 по нижним скосам
		Case 5  ' S5: отверстие мачты GPS Ø9; люк Л3 U-образный 937…1025, проём 130, вырез до низ + 35
			If hatch = "" Then
				Dim sg As PlanarSketch = cd.Sketches.Add(PlaneZ(cd, 180))
				sg.SketchCircles.AddByCenterRadius(P2(sg, 1072, 0, 180), 0.83)
				Ext(cd, sg, PartFeatureOperationEnum.kCutOperation, 30)
				' ред. 6.3: ввод проводов серво элеронов — в верхних скосах, x 941, z 172; ред. 7.5: Ø10 (было Ø8) — проходит штекер JR
				Dim sw5 As PlanarSketch = cd.Sketches.Add(cd.WorkPlanes.Item(2))
				sw5.SketchCircles.AddByCenterRadius(P2(sw5, 941, 0, 172), 0.5)
				Ext(cd, sw5, PartFeatureOperationEnum.kCutOperation, 200)
				' ред. 7.5: вывод силовых проводов заднего регулятора вниз — Ø14 в днище S5 на x 1110 (регулятор под балкой с x 1158)
				Dim sbt As PlanarSketch = cd.Sketches.Add(PlaneZ(cd, 131))
				sbt.SketchCircles.AddByCenterRadius(P2(sbt, 1110, 0, 131), 0.7)
				Ext(cd, sbt, PartFeatureOperationEnum.kCutOperation, 24)
			End If
			If hatch = "" Or hatch = "L3" Then
				Dim m As Integer = 10
				Dim xs(2 * m + 1) As Double, ys(2 * m + 1) As Double, zs(2 * m + 1) As Double
				For k As Integer = 0 To m
					Dim x As Double = 937 + 88 * k / m
					xs(k) = x : ys(k) = 0 : zs(k) = BotZ(x) - 5
					xs(2 * m + 1 - k) = x : ys(2 * m + 1 - k) = 0 : zs(2 * m + 1 - k) = BotZ(x) + 35
				Next
				Dim s3 As PlanarSketch = cd.Sketches.Add(cd.WorkPlanes.Item(2))
				Poly(s3, xs, ys, zs)
				Ext(cd, s3, cutOp, 130)
			End If
	End Select
	SavePart(doc, name, True)
End Sub

'  крышка Л3 — накладная (снаружи обшивки, перекрытие 6 мм): проём 130 × 88 остаётся полным для АКБ 126 × 84
Sub MakeCoverL3()
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	OctaLoft(cd, 931, 1045, -2.0, 57, PartFeatureOperationEnum.kNewBodyOperation, False)   ' ред. 6.4: 2,0 мм по вертикали (≥1,7 мм по нормали на подъёме хвоста)
	OctaLoft(cd, 930, 1046, 0, 58, PartFeatureOperationEnum.kCutOperation, False)
	Dim m As Integer = 12
	Dim xs(2 * m + 1) As Double, ys(2 * m + 1) As Double, zs(2 * m + 1) As Double
	For k As Integer = 0 To m
		Dim x As Double = 931 + 100.0 * k / m
		xs(k) = x : ys(k) = 0 : zs(k) = BotZ(x) - 5
		xs(2 * m + 1 - k) = x : ys(2 * m + 1 - k) = 0 : zs(2 * m + 1 - k) = BotZ(x) + 45
	Next
	Dim s3 As PlanarSketch = cd.Sketches.Add(cd.WorkPlanes.Item(2))
	Poly(s3, xs, ys, zs)
	Ext(cd, s3, PartFeatureOperationEnum.kIntersectOperation, 156)   ' ред. 6.5: ±78 (было ±71) — место под винты на скосах
	ChamHoles(cd, New Double() {950, 1005}, 74)   ' ред. 6.5: 4 винта M3; обшивку S5 сверлить Ø3,4 по отверстиям крышки
	SavePart(doc, "L3_lyuk_niz_nakladnoy_ASA", True)
End Sub
Sub BoxJ(cd As PartComponentDefinition, x0 As Double, x1 As Double, y0 As Double, y1 As Double, z0 As Double, z1 As Double)
	Dim zc As Double = (z0 + z1) / 2
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneZ(cd, zc))
	sk.SketchLines.AddAsTwoPointRectangle(P2(sk, x0, y0, zc), P2(sk, x1, y1, zc))
	Ext(cd, sk, PartFeatureOperationEnum.kJoinOperation, z1 - z0)
End Sub

Sub Cyl1(cd As PartComponentDefinition, x As Double, y As Double, z As Double, d As Double, L As Double)
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneX(cd, x))
	sk.SketchCircles.AddByCenterRadius(P2(sk, x, y, z), d / 20)
	Ext(cd, sk, PartFeatureOperationEnum.kCutOperation, L)
End Sub

' внутренний фланец стыка носового обтекателя: кольцо шириной 5 мм от обшивки внутрь, 4 отверстия по бортам
Sub Flange(cd As PartComponentDefinition, xa As Double, xb As Double, th As Double, dHole As Double)
	OctaLoft(cd, xa, xb, th - 0.05, 1, PartFeatureOperationEnum.kJoinOperation, False)
	OctaLoft(cd, xa - 0.01, xb + 0.01, th + 5, 1, PartFeatureOperationEnum.kCutOperation, False)
	Dim w As Double = HalfW(120)
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneX(cd, (xa + xb) / 2))
	For Each sy As Double In New Double() {1, -1}
		For Each zz As Double In New Double() {60, 108}
			sk.SketchCircles.AddByCenterRadius(P2(sk, (xa + xb) / 2, sy * (w - th - 2.5), zz), dHole / 20)
		Next
	Next
	Ext(cd, sk, PartFeatureOperationEnum.kCutOperation, 20)
End Sub

Sub S4Extras(cd As PartComponentDefinition)
	' бобышка: штык Ø25, гнездо балки Ø25,3, штифт Ø10 — ASA 100%
	Dim sk As PlanarSketch = cd.Sketches.Add(cd.WorkPlanes.Item(2))
	Dim px() As Double = {768, 824, 824, 923, 923, 900, 900, 824, 824, 768}
	Dim pz() As Double = {156, 156, 143.5, 143.5, 190, 190, 176.5, 176.5, 190, 190}
	Dim py(9) As Double
	Poly(sk, px, py, pz)
	Ext(cd, sk, PartFeatureOperationEnum.kJoinOperation, 96)
	' обрезать всё, что вышло за восьмигранный обвод
	Dim sk2 As PlanarSketch = cd.Sketches.Add(PlaneX(cd, 800))
	sk2.SketchLines.AddAsTwoPointRectangle(P2(sk2, 800, -200, -50), P2(sk2, 800, 200, 300))
	AddOcta(sk2, 800, 800, 0)
	Ext(cd, sk2, PartFeatureOperationEnum.kCutOperation, 600)
	' отверстие штыка Ø24,7 (под развёртку до Ø25,05) и штифта Ø10,1 — поперёк
	Dim sk3 As PlanarSketch = cd.Sketches.Add(cd.WorkPlanes.Item(2))
	sk3.SketchCircles.AddByCenterRadius(P2(sk3, 796, 0, 175), 2.47 / 2)
	Ext(cd, sk3, PartFeatureOperationEnum.kCutOperation, 300)
	Dim sk4 As PlanarSketch = cd.Sketches.Add(cd.WorkPlanes.Item(2))
	sk4.SketchCircles.AddByCenterRadius(P2(sk4, 915, 0, 182), 1.01 / 2)
	Ext(cd, sk4, PartFeatureOperationEnum.kCutOperation, 300)
	' гнездо балки Ø25,3 от торца до x = 812
	Dim sk5 As PlanarSketch = cd.Sketches.Add(PlaneX(cd, 929))
	sk5.SketchCircles.AddByCenterRadius(P2(sk5, 929, 0, 160), 2.53 / 2)
	Ext(cd, sk5, PartFeatureOperationEnum.kCutOperation, 234)
	' ред. 6.5: крепление полезной нагрузки — 4 гнезда Ø5,6 под термовставки M4 снизу бобышки (z 143,5…154)
	Dim sk6 As PlanarSketch = cd.Sketches.Add(PlaneZ(cd, 148.5))
	For Each xx As Double In New Double() {840, 905}
		For Each yy As Double In New Double() {-32, 32}
			sk6.SketchCircles.AddByCenterRadius(P2(sk6, xx, yy, 148.5), 0.28)
		Next
	Next
	Ext(cd, sk6, PartFeatureOperationEnum.kCutOperation, 11)
End Sub

' ---------- ред. 6.5: крепёж крышек люков ----------
' отверстие Ø d вдоль направления (dy, dz) в плоскости x: от s0 до s1 относительно точки (y0, z0)
Sub CylDir(cd As PartComponentDefinition, x As Double, y0 As Double, z0 As Double, dy As Double, dz As Double, d As Double, s0 As Double, s1 As Double)
	Dim L As Double = Math.Sqrt(dy * dy + dz * dz) : dy /= L : dz /= L
	Dim ny As Double = -dz, nz As Double = dy, r As Double = d / 2
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneX(cd, x))
	Dim a As SketchLine = sk.SketchLines.AddByTwoPoints(P2(sk, x, y0 + s0 * dy, z0 + s0 * dz), P2(sk, x, y0 + s1 * dy, z0 + s1 * dz))
	Dim b As SketchLine = sk.SketchLines.AddByTwoPoints(a.EndSketchPoint, P2(sk, x, y0 + s1 * dy + r * ny, z0 + s1 * dz + r * nz))
	Dim c As SketchLine = sk.SketchLines.AddByTwoPoints(b.EndSketchPoint, P2(sk, x, y0 + s0 * dy + r * ny, z0 + s0 * dz + r * nz))
	sk.SketchLines.AddByTwoPoints(c.EndSketchPoint, a.StartSketchPoint)
	cd.Features.RevolveFeatures.AddFull(sk.Profiles.AddForSolid(), a, PartFeatureOperationEnum.kCutOperation)
End Sub
' точка на нижнем скосе (сторона sy) с |y| = ya на наружной поверхности: возвращает z
Function LowChamZ(x As Double, ya As Double) As Double
	Dim ys() As Double = Nothing, zs() As Double = Nothing
	Octa(x, 0, ys, zs)
	Return zs(0) + (ya - ys(0)) * (zs(1) - zs(0)) / (ys(1) - ys(0))
End Function
Sub TopHoles(cd As PartComponentDefinition, xs() As Double)
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneZ(cd, 190))
	For Each xx As Double In xs
		For Each yy As Double In New Double() {-40, 40}
			sk.SketchCircles.AddByCenterRadius(P2(sk, xx, yy, 190), 0.17)    ' Ø3,4 под винт M3
		Next
	Next
	Ext(cd, sk, PartFeatureOperationEnum.kCutOperation, 24)
End Sub
Sub ChamHoles(cd As PartComponentDefinition, xs() As Double, ya As Double)
	For Each xx As Double In xs
		For Each sy As Integer In New Integer() {1, -1}
			CylDir(cd, xx, sy * ya, LowChamZ(xx, ya), sy, -1, 3.4, -5, 4)      ' по наружной нормали скоса
		Next
	Next
End Sub

' ---------- шпангоуты-замки Ш1–Ш4: восьмигранное кольцо 8 мм, бурт 2 мм, полки под обшивку спереди/сзади ----------
Sub MakeFrame(n As Integer, xb As Double)
	Dim tf As Double = skinT(n - 1)            ' обшивка спереди
	Dim tr As Double = skinT(n)                ' обшивка сзади
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneX(cd, xb))
	AddOcta(sk, xb, xb, 0)
	AddOcta(sk, xb, xb, 8)
	Dim ys() As Double = Nothing, zs() As Double = Nothing
	Octa(xb, 0, ys, zs)
	Dim w As Double = ys(1), zb As Double = zs(0), zt As Double = zs(3), c As Double = zs(1) - zs(0)
	For Each sy As Double In New Double() {1, -1}
		sk.SketchCircles.AddByCenterRadius(P2(sk, xb, sy * (w - 4.6), zb + c + 6), 0.205)
		sk.SketchCircles.AddByCenterRadius(P2(sk, xb, sy * (w - 4.6), zt - c - 6), 0.205)
	Next
	' гнёзда стрингеров Ø2,1 в восьми углах
	Dim gy() As Double = Nothing, gz() As Double = Nothing
	Octa(xb, Math.Max(tf, tr) + 0.15 + 0.85, gy, gz)   ' ред. 6.4: открытый паз к обшивке (без плёнки 0,05 мм)
	For i As Integer = 0 To 7
		sk.SketchCircles.AddByCenterRadius(P2(sk, xb, gy(i), gz(i)), 0.105)
	Next
	Ext(cd, sk, PartFeatureOperationEnum.kNewBodyOperation, 12)
	If n = 2 Or n = 3 Then
		Dim sr As PlanarSketch = cd.Sketches.Add(PlaneX(cd, xb))
		For Each sy As Double In New Double() {1, -1}
			sr.SketchCircles.AddByCenterRadius(P2(sr, xb, sy * 45, 8), 0.6)
		Next
		Ext(cd, sr, PartFeatureOperationEnum.kJoinOperation, 12)
	End If
	' полки: по 5 мм с каждой стороны бурта, глубина = толщина обшивки + 0,15; по фактическому обводу (лофт)
	For Each side As Integer In New Integer() {-1, 1}
		Dim t As Double = If(side < 0, tf, tr)
		Dim xlo As Double = If(side < 0, xb - 6, xb + 1), xhi As Double = If(side < 0, xb - 1, xb + 6)
		OctaLoft(cd, xlo, xhi, -3, 1, PartFeatureOperationEnum.kCutOperation, False)
		OctaLoft(cd, xlo, xhi, t + 0.15, 1, PartFeatureOperationEnum.kJoinOperation, False)
		OctaLoft(cd, xlo - 0.01, xhi + 0.01, 8, 1, PartFeatureOperationEnum.kCutOperation, False)
	Next
	' отверстия заново (сквозь всю толщину кольца)
	Dim sh2 As PlanarSketch = cd.Sketches.Add(PlaneX(cd, xb))
	For Each sy As Double In New Double() {1, -1}
		sh2.SketchCircles.AddByCenterRadius(P2(sh2, xb, sy * (w - 4.6), zb + c + 6), 0.205)
		sh2.SketchCircles.AddByCenterRadius(P2(sh2, xb, sy * (w - 4.6), zt - c - 6), 0.205)
		If n = 2 Or n = 3 Then sh2.SketchCircles.AddByCenterRadius(P2(sh2, xb, sy * 45, 8), 0.305)
	Next
	For i As Integer = 0 To 7
		sh2.SketchCircles.AddByCenterRadius(P2(sh2, xb, gy(i), gz(i)), 0.105)
	Next
	Ext(cd, sh2, PartFeatureOperationEnum.kCutOperation, 14)
	SavePart(doc, "Sh" & n & "_shpangout_x" & xb & "_ASA", True)
End Sub

' ---------- Ш5: заглушка-хомут 1138…1150, полка под обшивку S5 спереди, отверстие балки Ø25,3 ----------
Sub MakeCap()
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneX(cd, 1144))
	AddOcta(sk, 1144, 1150, 0)
	sk.SketchCircles.AddByCenterRadius(P2(sk, 1144, 0, 160), 2.53 / 2)
	Ext(cd, sk, PartFeatureOperationEnum.kNewBodyOperation, 12)
	OctaLoft(cd, 1137.99, 1144, -3, 1, PartFeatureOperationEnum.kCutOperation, False)
	OctaLoft(cd, 1137.99, 1144, 2.15, 1, PartFeatureOperationEnum.kJoinOperation, False)   ' ред. 6.5: обшивка S5 2,0 + 0,15 (было 1,65 — натяг 0,35)
	Cyl1(cd, 1144, 0, 160, 25.3, 14)
	SavePart(doc, "Sh5_zaglushka_x1150_ASA", True)
End Sub

' ---------- карбоновые трубы и прутки ----------
Function MakeTube(name As String, axis As String, cx As Double, cy As Double, cz As Double, D As Double, wall As Double, L As Double) As String
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim sk As PlanarSketch
	If axis = "X" Then
		sk = cd.Sketches.Add(PlaneX(cd, cx))
	Else
		sk = cd.Sketches.Add(PlaneY(cd, cy))
	End If
	sk.SketchCircles.AddByCenterRadius(P2(sk, cx, cy, cz), D / 20)
	If wall > 0 Then sk.SketchCircles.AddByCenterRadius(P2(sk, cx, cy, cz), (D - 2 * wall) / 20)
	Ext(cd, sk, PartFeatureOperationEnum.kNewBodyOperation, L)
	Dim p As String = SavePartNoList(doc, name)
	Return p
End Function
Function SavePartNoList(doc As PartDocument, name As String) As String
	Dim p As String = System.IO.Path.Combine(folder, name & ".ipt")
	If System.IO.File.Exists(p) Then System.IO.File.Delete(p)
	doc.SaveAs(p, False)
	doc.Close(True)
	sb.AppendLine(name & ": OK")
	Return p
End Function

' ---------- консоль крыла (справочная EPS-модель; печатное крыло строит vtol_rev6_wing.vb и заменяет её в сборке):
'            NACA 4412 (острая ЗК), корень y = 90, законцовка y = 1500 ----------
Function AirPt(sk As PlanarSketch, xc As Double, upper As Boolean, c As Double, xle As Double, y As Double) As Point2d
	Dim yt As Double = 5 * 0.12 * (0.2969 * Math.Sqrt(xc) - 0.126 * xc - 0.3516 * xc ^ 2 + 0.2843 * xc ^ 3 - 0.1015 * xc ^ 4)
	Dim yc As Double
	If xc < 0.4 Then
		yc = 0.04 / 0.16 * (0.8 * xc - xc ^ 2)
	Else
		yc = 0.04 / 0.36 * (0.2 + 0.8 * xc - xc ^ 2)
	End If
	Dim yy As Double = If(upper, yc + yt, yc - yt)
	Dim inc As Double = 2 * Math.PI / 180
	Dim mx As Double = xle + c * (xc * Math.Cos(inc) + yy * Math.Sin(inc))
	Dim mz As Double = 166.5 + c * (-xc * Math.Sin(inc) + yy * Math.Cos(inc))   ' ред. 6.4: NACA 4412, хорды на z 166,5
	Return P2(sk, mx, y, mz)
End Function
Function WingProfile(cd As PartComponentDefinition, yAbs As Double, side As Integer) As Profile
	Dim y As Double = side * yAbs
	Dim c As Double = 384 - 134 * yAbs / 1500
	Dim xle As Double = 796 - 0.25 * c
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneY(cd, y))
	Dim n As Integer = 24
	Dim up As ObjectCollection = ThisApplication.TransientObjects.CreateObjectCollection()
	For k As Integer = n To 0 Step -1
		up.Add(AirPt(sk, (1 - Math.Cos(Math.PI * k / n)) / 2, True, c, xle, y))
	Next
	Dim s1 As SketchSpline = sk.SketchSplines.Add(up)
	Dim lo As ObjectCollection = ThisApplication.TransientObjects.CreateObjectCollection()
	lo.Add(s1.EndSketchPoint)
	For k As Integer = 1 To n - 1
		lo.Add(AirPt(sk, (1 - Math.Cos(Math.PI * k / n)) / 2, False, c, xle, y))
	Next
	lo.Add(s1.StartSketchPoint)
	sk.SketchSplines.Add(lo)
	Return sk.Profiles.AddForSolid()
End Function
Function MakeWing(side As Integer) As String
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim oc As ObjectCollection = ThisApplication.TransientObjects.CreateObjectCollection()
	oc.Add(WingProfile(cd, 90, side))
	oc.Add(WingProfile(cd, 1500, side))
	Dim ld As LoftDefinition = cd.Features.LoftFeatures.CreateLoftDefinition(oc, PartFeatureOperationEnum.kNewBodyOperation)
	cd.Features.LoftFeatures.Add(ld)
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneY(cd, side * 445))
	sk.SketchCircles.AddByCenterRadius(P2(sk, 796, side * 445, 175), 2.71 / 2)
	Ext(cd, sk, PartFeatureOperationEnum.kCutOperation, 710)
	Return SavePartNoList(doc, If(side > 0, "Konsol_prav_EPS", "Konsol_lev_EPS"))
End Function
End Class
