' VTOL tilt-tri, ред. 7.3 (V-оперение с установкой −2°) — сервоприводы и моторы в сборке: макеты серво (с ушами, валом и качалкой), тяги и левые кабанчики.
' Только для сборки и проверки зазоров (STL не пишутся; кабанчики печатаются по 2 шт. из файлов правой стороны).
'   элероны: KST X15-1208 (35,5 × 15 × 32,5) в кассете снизу консоли, вал вдоль размаха наружу, качалка 24 мм вниз, тяга M2 ≈ 50
'   V-оперение: KST X15-1208 в кассете сегмента 1 (+n), вал вдоль размаха, качалка 24 мм по +n, тяга M2 ≈ 96 (вдоль x)
'   наклон передний (ред. 7): KST X20-8.4-50 соосно оси наклона в носу Г1 (корпус x 339,75…380,25), диск 25T Ø20 → муфта → вилка; тяг нет
'   моторы (ред. 7): Hobbywing V6215 Ø68,7 × 39,3 — передние на вилке (x 234,7…274), задний на плече (x 1728…1767,3)
'   наклон задний: KST X20-8.4-50 под узлом V (x 1430…1470), качалка R20 под 45° назад-вверх (крейсер), тяга Ø6×4 L 240 к рычагу R20 по левому борту балки (ред. 6.7)
' Перезапуск безопасен: прежние вхождения Servo_*, Tyaga_*, *_sborka удаляются из сборки.
Class ThisRule
Private sb As New System.Text.StringBuilder
Private folder As String
Private files As New System.Collections.Generic.List(Of String)
Private Const ZN As Double = 171.5, YN As Double = 750.0, ZB As Double = 160.0
Private Const ANG As Double = 44.0, S0 As Double = 12.5, SL As Double = 650.0, XQ As Double = 1352.5
Private Const INC As Double = -2.0      ' ред. 7.3: установка панелей V −2° вокруг оси лонжерона (как vtol_rev6_tail.vb)

Sub Main()
	folder = System.IO.Path.Combine(System.Environment.GetFolderPath(System.Environment.SpecialFolder.DesktopDirectory), "VTOL", "1_Model")
	Safe("Очистка сборки", Sub() ClearMine())     ' ред. 7.3: открытую сборку можно не закрывать
	For Each sd As Integer In New Integer() {1, -1}
		Dim s As Integer = sd, sn As String = If(sd > 0, "prav", "lev")
		Safe("Servo elerona " & sn, Sub() MakeAilServo(s, "Servo_KST_elerona_" & sn))
		Safe("Tyaga elerona " & sn, Sub() MakeAilRod(s, "Tyaga_elerona_" & sn))
		Safe("Servo V " & sn, Sub() MakeVServo(s, "Servo_KST_V_" & sn))
		Safe("Tyaga V " & sn, Sub() MakeVRod(s, "Tyaga_V_" & sn))
	Next
	Safe("Kabanchik elerona lev", Sub() MakeAilHorn(-1, "Kabanchik_elerona_lev_sborka"))
	Safe("Kabanchik V lev", Sub() MakeVHorn(-1, "Kabanchik_V_lev_sborka"))
	Safe("Servo naklona pered", Sub() MakeTiltServoF("Servo_KST_naklon_pered"))
	Safe("Motor pered", Sub() MakeMotor("Motor_V6215_pered", 234.7, 274, YN, ZN))
	Safe("Motor zad", Sub() MakeMotor("Motor_V6215_zad", 1728, 1767.3, 0, ZB))
	Safe("Servo naklona zad", Sub() MakeTiltServoR("Servo_KST_naklon_zad"))
	Safe("Tyaga naklona zad", Sub() MakeRodPart("Tyaga_naklona_zad", 1460 + 20 * Math.Cos(Math.PI / 4), -22.75, ZB - 29.5 + 20 * Math.Sin(Math.PI / 4), 1700 + 20 * Math.Cos(-Math.PI / 4), -25, ZB + 20 * Math.Sin(-Math.PI / 4), 6))   ' ред. 6.7: качалка 45° назад, L 240
	Try
		Dim ap As String = System.IO.Path.Combine(folder, "VTOL_rev6_sborka.iam")
		Dim asm As AssemblyDocument = Nothing
		For Each d As Document In ThisApplication.Documents
			Try
				If d.DocumentType = DocumentTypeEnum.kAssemblyDocumentObject AndAlso String.Equals(d.FullFileName, ap, StringComparison.OrdinalIgnoreCase) Then asm = d
			Catch
			End Try
		Next
		If asm Is Nothing Then asm = ThisApplication.Documents.Open(ap, True)
		Dim tg As TransientGeometry = ThisApplication.TransientGeometry
		Dim del As New System.Collections.Generic.List(Of ComponentOccurrence)
		For Each o As ComponentOccurrence In asm.ComponentDefinition.Occurrences
			If IsMine(o.Name) Then del.Add(o)     ' ред. 7.3: только свои детали (раньше удалялись и серво/тяги шасси)
		Next
		For Each o As ComponentOccurrence In del
			o.Delete()
		Next
		For Each f As String In files
			Dim occ As ComponentOccurrence = asm.ComponentDefinition.Occurrences.Add(f, tg.CreateMatrix())
			occ.Grounded = True
			Dim nm As String = System.IO.Path.GetFileNameWithoutExtension(f)
			If nm.StartsWith("Servo_KST_naklon_pered") Or nm.StartsWith("Motor_V6215_pered") Then
				Dim m2 As Matrix = tg.CreateMatrix()
				m2.SetTranslation(tg.CreateVector(0, -2 * YN / 10, 0))
				Dim o2 As ComponentOccurrence = asm.ComponentDefinition.Occurrences.Add(f, m2)
				o2.Grounded = True
			End If
		Next
		asm.Save()
		ThisApplication.ActiveView.Fit()
		sb.AppendLine("Сборка: серво, тяги, моторы и левые кабанчики добавлены — OK")
	Catch ex As Exception
		sb.AppendLine("Сборка: ОШИБКА " & ex.Message)
	End Try
	MessageBox.Show(sb.ToString(), "VTOL ред. 7 — серво и моторы в сборке")
End Sub

' ред. 7.3: детали этого правила (серво и тяги шасси — в vtol_rev7_shassi.vb, их не трогать)
Private mine() As String = {"Servo_KST_elerona", "Tyaga_elerona", "Servo_KST_V_", "Tyaga_V_", "Kabanchik_elerona_lev_sborka", "Kabanchik_V_lev_sborka", "Servo_KST_naklon", "Motor_V6215", "Tyaga_naklona"}
Function IsMine(nm As String) As Boolean
	For Each s As String In mine
		If nm.StartsWith(s) Then Return True
	Next
	Return False
End Function
Sub ClearMine()
	Dim ap As String = System.IO.Path.Combine(folder, "VTOL_rev6_sborka.iam")
	Dim asm As AssemblyDocument = Nothing
	For Each d As Document In ThisApplication.Documents
		Try
			If d.DocumentType = DocumentTypeEnum.kAssemblyDocumentObject AndAlso String.Equals(d.FullFileName, ap, StringComparison.OrdinalIgnoreCase) Then asm = d
		Catch
		End Try
	Next
	If asm Is Nothing Then Return
	Dim del As New System.Collections.Generic.List(Of ComponentOccurrence)
	For Each o As ComponentOccurrence In asm.ComponentDefinition.Occurrences
		If IsMine(o.Name) Then del.Add(o)
	Next
	For Each o As ComponentOccurrence In del
		Try
			o.Delete()
		Catch
		End Try
	Next
	asm.Update()
	asm.Save()
	Dim toClose As New System.Collections.Generic.List(Of Document)
	For Each d As Document In ThisApplication.Documents
		Try
			If d.Views.Count = 0 AndAlso IsMine(System.IO.Path.GetFileName(d.FullFileName)) Then toClose.Add(d)
		Catch
		End Try
	Next
	For Each d As Document In toClose
		Try
			d.Close(True)
		Catch
		End Try
	Next
	sb.AppendLine("Очистка: удалено вхождений " & del.Count & ", закрыто документов " & toClose.Count)
End Sub
Sub Safe(nm As String, a As Action)
	Try
		a()
	Catch ex As Exception
		sb.AppendLine(nm & ": ОШИБКА " & ex.Message)
	End Try
End Sub

' ---------- служебные ----------
Function NewPart() As PartDocument
	Dim t As String = ThisApplication.FileManager.GetTemplateFile(DocumentTypeEnum.kPartDocumentObject, SystemOfMeasureEnum.kMetricSystemOfMeasure)
	Return ThisApplication.Documents.Add(DocumentTypeEnum.kPartDocumentObject, t, False)
End Function
Sub SavePart(doc As PartDocument, name As String)
	Dim p As String = System.IO.Path.Combine(folder, name & ".ipt")
	If System.IO.File.Exists(p) Then System.IO.File.Delete(p)
	doc.SaveAs(p, False)
	doc.Close(True)
	sb.AppendLine(name & ": OK")
	files.Add(p)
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
Sub Ext(cd As PartComponentDefinition, sk As PlanarSketch, op As PartFeatureOperationEnum, totalMm As Double)
	Dim ed As ExtrudeDefinition = cd.Features.ExtrudeFeatures.CreateExtrudeDefinition(sk.Profiles.AddForSolid(), op)
	ed.SetDistanceExtent(totalMm / 10, PartFeatureExtentDirectionEnum.kSymmetricExtentDirection)
	cd.Features.ExtrudeFeatures.Add(ed)
End Sub
Function Op(first As Boolean) As PartFeatureOperationEnum
	Return If(first, PartFeatureOperationEnum.kNewBodyOperation, PartFeatureOperationEnum.kJoinOperation)
End Function
' брус в осях ЛА
Sub Box(cd As PartComponentDefinition, x0 As Double, x1 As Double, y0 As Double, y1 As Double, z0 As Double, z1 As Double, o As PartFeatureOperationEnum)
	Dim zc As Double = (z0 + z1) / 2
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneZ(cd, zc))
	sk.SketchLines.AddAsTwoPointRectangle(P2(sk, x0, Math.Min(y0, y1), zc), P2(sk, x1, Math.Max(y0, y1), zc))
	Ext(cd, sk, o, Math.Abs(z1 - z0))
End Sub
' цилиндр (вал) вдоль y
Sub CylY(cd As PartComponentDefinition, x As Double, y0 As Double, y1 As Double, z As Double, d As Double, o As PartFeatureOperationEnum)
	Dim ym As Double = (y0 + y1) / 2
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneY(cd, ym))
	sk.SketchCircles.AddByCenterRadius(P2(sk, x, ym, z), d / 20)
	Ext(cd, sk, o, Math.Abs(y1 - y0))
End Sub
' тяга: цилиндр Ø d от точки 0 до точки 1 (произвольное направление)
Sub Rod(cd As PartComponentDefinition, x0 As Double, y0 As Double, z0 As Double, x1 As Double, y1 As Double, z1 As Double, d As Double, o As PartFeatureOperationEnum)
	Dim tg As TransientGeometry = ThisApplication.TransientGeometry
	Dim dx As Double = x1 - x0, dy As Double = y1 - y0, dz As Double = z1 - z0
	Dim L As Double = Math.Sqrt(dx * dx + dy * dy + dz * dz)
	Dim ux As Double = dx / L, uy As Double = dy / L, uz As Double = dz / L
	Dim ax As Double = 0, ay As Double = 0, az As Double = 1
	If Math.Abs(uz) > 0.9 Then ax = 1 : az = 0
	Dim e1x As Double = uy * az - uz * ay, e1y As Double = uz * ax - ux * az, e1z As Double = ux * ay - uy * ax
	Dim e1l As Double = Math.Sqrt(e1x * e1x + e1y * e1y + e1z * e1z)
	e1x /= e1l : e1y /= e1l : e1z /= e1l
	Dim e2x As Double = uy * e1z - uz * e1y, e2y As Double = uz * e1x - ux * e1z, e2z As Double = ux * e1y - uy * e1x
	Dim wp As WorkPlane = cd.WorkPlanes.AddFixed(tg.CreatePoint(x0 / 10, y0 / 10, z0 / 10), tg.CreateUnitVector(e1x, e1y, e1z), tg.CreateUnitVector(e2x, e2y, e2z))
	wp.Visible = False
	Dim sk As PlanarSketch = cd.Sketches.Add(wp)
	sk.SketchCircles.AddByCenterRadius(P2(sk, x0, y0, z0), d / 20)
	Dim ed As ExtrudeDefinition = cd.Features.ExtrudeFeatures.CreateExtrudeDefinition(sk.Profiles.AddForSolid(), o)
	ed.SetDistanceExtent(L / 10, PartFeatureExtentDirectionEnum.kPositiveExtentDirection)
	cd.Features.ExtrudeFeatures.Add(ed)
End Sub
Sub MakeRodPart(name As String, x0 As Double, y0 As Double, z0 As Double, x1 As Double, y1 As Double, z1 As Double, d As Double)
	Dim doc As PartDocument = NewPart()
	Rod(doc.ComponentDefinition, x0, y0, z0, x1, y1, z1, d, PartFeatureOperationEnum.kNewBodyOperation)
	SavePart(doc, name)
End Sub

' ---------- крыло (как vtol_rev6_wing.vb) ----------
Function Cw(y As Double) As Double
	Return 384 - 134 * Math.Abs(y) / 1500
End Function
Function XLw(y As Double) As Double
	Return 796 - 0.25 * Cw(y)
End Function
Function XF(y As Double, f As Double) As Double
	Return XLw(y) + f * Cw(y)
End Function
Function ZSurf(yAbs As Double, x As Double, upper As Boolean) As Double
	Dim c As Double = Cw(yAbs), xle As Double = XLw(yAbs)
	Dim inc As Double = 2 * Math.PI / 180
	Dim lo As Double = 0, hi As Double = 1, zz As Double = 166.5
	For it As Integer = 1 To 50
		Dim xc As Double = (lo + hi) / 2
		Dim yt As Double = 5 * 0.12 * (0.2969 * Math.Sqrt(xc) - 0.126 * xc - 0.3516 * xc ^ 2 + 0.2843 * xc ^ 3 - 0.1015 * xc ^ 4)
		Dim yc As Double = If(xc < 0.4, 0.04 / 0.16 * (0.8 * xc - xc ^ 2), 0.04 / 0.36 * (0.2 + 0.8 * xc - xc ^ 2))
		Dim yy As Double = If(upper, yc + yt, yc - yt)
		Dim mx As Double = xle + c * (xc * Math.Cos(inc) + yy * Math.Sin(inc))
		zz = 166.5 + c * (-xc * Math.Sin(inc) + yy * Math.Cos(inc))
		If mx < x Then lo = xc Else hi = xc
	Next
	Return zz
End Function
Function ZLo(yAbs As Double, x As Double) As Double
	Return ZSurf(yAbs, x, False)
End Function
Function ServoZh() As Double
	Dim m As Double = -1000
	For Each yy As Double In New Double() {875.5, 887, 898, 909, 921}
		For xx As Double = 860.8 To 916.9 Step 4
			m = Math.Max(m, ZLo(yy, xx))
		Next
	Next
	Return m + 1.6
End Function
Function HornTop() As Double
	Dim x84 As Double = XF(915, 0.845), x90 As Double = XF(915, 0.9)
	Return Math.Min(Math.Max(ZLo(915, x84), ZLo(915, x90)) + 5, ZSurf(915, x90, True) - 2)
End Function
' серво элерона: корпус x 871…906,5, |y| 878…910,5, z zh…zh+15; уши на стойках крышки |y| 902…904; вал x 897, z zh+7,5
Sub MakeAilServo(side As Integer, name As String)
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim zh As Double = ServoZh()
	Box(cd, 871, 906.5, side * 878, side * 910.5, zh, zh + 15, Op(True))
	Box(cd, 864.8, 912.8, side * 902, side * 904, zh + 2, zh + 13, Op(False))
	CylY(cd, 897, side * 910.5, side * 913.2, zh + 7.5, 5, Op(False))
	Box(cd, 894, 900, side * 913.2, side * 916.2, zh + 7.5 - 26.5, zh + 7.5 + 3, Op(False))    ' качалка 24 мм вниз
	SavePart(doc, name)
End Sub
Sub MakeAilRod(side As Integer, name As String)
	Dim zo As Double = ServoZh() + 7.5 - 24
	MakeRodPart(name, 897, side * 914.75, zo, XF(915, 0.745), side * 914.75, zo, 2)
End Sub
' кабанчик элерона (копия vtol_rev6_wing.vb, сторона side)
Sub MakeAilHorn(side As Integer, name As String)
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim x84 As Double = XF(915, 0.845), x90 As Double = XF(915, 0.9)
	Dim zA As Double = ZLo(915, x84), zB As Double = ZLo(915, x90), zt As Double = HornTop()
	Dim xh As Double = XF(915, 0.745), zo As Double = ServoZh() + 7.5 - 24
	Dim y As Double = side * 915
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneY(cd, y))
	Dim xs() As Double = {x90, x84, x84, xh - 4.5, xh - 4.5, xh - 1.5, xh + 3, x90}
	Dim zs() As Double = {zt - 0.2, zt - 0.2, zA - 1, zo + 2.5, zo - 2, zo - 4.5, zo - 4.5, zB - 1}
	PolyXZ(sk, xs, y, zs)
	Ext(cd, sk, PartFeatureOperationEnum.kNewBodyOperation, 3)
	Dim sh As PlanarSketch = cd.Sketches.Add(PlaneY(cd, y))
	sh.SketchCircles.AddByCenterRadius(P2(sh, xh, y, zo), 0.105)
	Ext(cd, sh, PartFeatureOperationEnum.kCutOperation, 10)
	SavePart(doc, name)
End Sub
Sub PolyXZ(sk As PlanarSketch, xs() As Double, y As Double, zs() As Double)
	Dim first As SketchLine = Nothing, prev As SketchLine = Nothing
	Dim n As Integer = xs.Length
	For i As Integer = 0 To n - 1
		Dim j As Integer = (i + 1) Mod n
		Dim ln As SketchLine
		If prev Is Nothing Then
			ln = sk.SketchLines.AddByTwoPoints(P2(sk, xs(i), y, zs(i)), P2(sk, xs(j), y, zs(j)))
			first = ln
		ElseIf j = 0 Then
			ln = sk.SketchLines.AddByTwoPoints(prev.EndSketchPoint, first.StartSketchPoint)
		Else
			ln = sk.SketchLines.AddByTwoPoints(prev.EndSketchPoint, P2(sk, xs(j), y, zs(j)))
		End If
		prev = ln
	Next
End Sub

' ---------- V-оперение (как vtol_rev6_tail.vb) ----------
Function Ch(s As Double) As Double
	Return 410 - 120 * (s - S0) / SL
End Function
Function Xle(s As Double) As Double
	Return XQ - 0.25 * Ch(s)
End Function
Function Yt(xc As Double) As Double
	xc = Math.Max(0, Math.Min(1, xc))
	Return 5 * 0.1 * (0.2969 * Math.Sqrt(xc) - 0.126 * xc - 0.3516 * xc ^ 2 + 0.2843 * xc ^ 3 - 0.1015 * xc ^ 4)
End Function
Function NOut(x As Double, s As Double) As Double
	Return Yt((x - Xle(s)) / Ch(s)) * Ch(s)
End Function
Function VNh() As Double
	Dim m As Double = 1000
	For Each ss As Double In New Double() {87.5, 99, 110, 121, 133}
		For xx As Double = 1394.75 To 1450.8 Step 4
			m = Math.Min(m, NOut(xx, ss))
		Next
	Next
	Return m - 1.6
End Function
Sub RotXN(x As Double, n As Double, ByRef xr As Double, ByRef nr As Double)
	Dim i As Double = INC * Math.PI / 180
	Dim dx As Double = x - XQ
	xr = XQ + dx * Math.Cos(i) + n * Math.Sin(i)
	nr = -dx * Math.Sin(i) + n * Math.Cos(i)
End Sub
Function UX(side As Integer) As UnitVector
	Dim a As Double = ANG * Math.PI / 180, i As Double = INC * Math.PI / 180
	Return ThisApplication.TransientGeometry.CreateUnitVector(Math.Cos(i), Math.Sin(i) * side * Math.Sin(a), -Math.Sin(i) * Math.Cos(a))
End Function
Function UNn(side As Integer) As UnitVector
	Dim a As Double = ANG * Math.PI / 180, i As Double = INC * Math.PI / 180
	Return ThisApplication.TransientGeometry.CreateUnitVector(Math.Sin(i), -Math.Cos(i) * side * Math.Sin(a), Math.Cos(i) * Math.Cos(a))
End Function
Function VP(side As Integer, s As Double, x As Double, n As Double) As Point
	Dim a As Double = ANG * Math.PI / 180
	Dim x0 As Double = x, n0 As Double = n
	RotXN(x0, n0, x, n)
	Dim y As Double = side * (s * Math.Cos(a) - n * Math.Sin(a))
	Dim z As Double = ZB + s * Math.Sin(a) + n * Math.Cos(a)
	Return ThisApplication.TransientGeometry.CreatePoint(x / 10, y / 10, z / 10)
End Function
Function VS(sk As PlanarSketch, side As Integer, s As Double, x As Double, n As Double) As Point2d
	Return sk.ModelToSketchSpace(VP(side, s, x, n))
End Function
Function PlaneN(cd As PartComponentDefinition, side As Integer, n As Double) As WorkPlane
	Dim a As Double = ANG * Math.PI / 180
	Dim tg As TransientGeometry = ThisApplication.TransientGeometry
	Dim wp As WorkPlane = cd.WorkPlanes.AddFixed(VP(side, 0, XQ, n), UX(side), tg.CreateUnitVector(0, side * Math.Cos(a), Math.Sin(a)))
	wp.Visible = False
	Return wp
End Function
Function PlaneS(cd As PartComponentDefinition, side As Integer, s As Double) As WorkPlane
	Dim a As Double = ANG * Math.PI / 180
	Dim tg As TransientGeometry = ThisApplication.TransientGeometry
	Dim wp As WorkPlane = cd.WorkPlanes.AddFixed(VP(side, s, XQ, 0), UX(side), UNn(side))
	wp.Visible = False
	Return wp
End Function
' брус в осях панели (x, s, n)
Sub BoxV(cd As PartComponentDefinition, side As Integer, x0 As Double, x1 As Double, s0 As Double, s1 As Double, n0 As Double, n1 As Double, o As PartFeatureOperationEnum)
	Dim nm As Double = (n0 + n1) / 2
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneN(cd, side, nm))
	sk.SketchLines.AddAsTwoPointRectangle(VS(sk, side, s0, x0, nm), VS(sk, side, s1, x1, nm))
	Ext(cd, sk, o, n1 - n0)
End Sub
' цилиндр вдоль размаха панели
Sub CylS(cd As PartComponentDefinition, side As Integer, x As Double, n As Double, d As Double, sa As Double, sb As Double, o As PartFeatureOperationEnum)
	Dim sm As Double = (sa + sb) / 2
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneS(cd, side, sm))
	sk.SketchCircles.AddByCenterRadius(VS(sk, side, sm, x, n), d / 20)
	Ext(cd, sk, o, sb - sa)
End Sub
Function VPt(side As Integer, s As Double, x As Double, n As Double, k As Integer) As Double
	Dim p As Point = VP(side, s, x, n)
	If k = 0 Then Return p.X * 10
	If k = 1 Then Return p.Y * 10
	Return p.Z * 10
End Function
' серво V: корпус x 1405…1440,5, s 90…122,5, n nh−15…nh; уши на стойках крышки s 114…116; вал x 1431, n nh−7,5
Sub MakeVServo(side As Integer, name As String)
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim nh As Double = VNh()
	BoxV(cd, side, 1405, 1440.5, 90, 122.5, nh - 15, nh, Op(True))
	BoxV(cd, side, 1398.75, 1446.75, 114, 116, nh - 13, nh - 2, Op(False))
	CylS(cd, side, 1431, nh - 7.5, 5, 122.5, 125, Op(False))
	BoxV(cd, side, 1428, 1434, 125, 128, nh - 7.5 - 3, nh - 7.5 + 26.5, Op(False))    ' качалка 24 мм по +n
	SavePart(doc, name)
End Sub
Sub MakeVRod(side As Integer, name As String)
	Dim nn As Double = VNh() - 7.5 + 24
	Dim xh As Double = Xle(126.5) + 0.705 * Ch(126.5)
	MakeRodPart(name, VPt(side, 126.5, 1431, nn, 0), VPt(side, 126.5, 1431, nn, 1), VPt(side, 126.5, 1431, nn, 2), _
		VPt(side, 126.5, xh, nn, 0), VPt(side, 126.5, xh, nn, 1), VPt(side, 126.5, xh, nn, 2), 2)
End Sub
' кабанчик руля V (копия vtol_rev6_tail.vb, сторона side)
Sub MakeVHorn(side As Integer, name As String)
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim s As Double = 126.5, c As Double = Ch(126.5), xl As Double = Xle(126.5)
	Dim x82 As Double = xl + 0.82 * c, x88 As Double = xl + 0.88 * c, xh As Double = xl + 0.705 * c
	Dim nA As Double = NOut(x82, s), nB As Double = NOut(x88, s), nI As Double = nB - 4.5
	Dim no As Double = VNh() - 7.5 + 24
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneS(cd, side, s))
	Dim xs() As Double = {x88, x82, x82, xh - 4.5, xh - 4.5, xh - 1.5, xh + 3, x88}
	Dim ns() As Double = {nI, nI, nA + 1, no - 2.5, no + 2, no + 4.5, no + 4.5, nB + 1}
	Dim first As SketchLine = Nothing, prev As SketchLine = Nothing
	For i As Integer = 0 To 7
		Dim j As Integer = (i + 1) Mod 8
		Dim ln As SketchLine
		If prev Is Nothing Then
			ln = sk.SketchLines.AddByTwoPoints(VS(sk, side, s, xs(i), ns(i)), VS(sk, side, s, xs(j), ns(j)))
			first = ln
		ElseIf j = 0 Then
			ln = sk.SketchLines.AddByTwoPoints(prev.EndSketchPoint, first.StartSketchPoint)
		Else
			ln = sk.SketchLines.AddByTwoPoints(prev.EndSketchPoint, VS(sk, side, s, xs(j), ns(j)))
		End If
		prev = ln
	Next
	Ext(cd, sk, PartFeatureOperationEnum.kNewBodyOperation, 3)
	Dim sh As PlanarSketch = cd.Sketches.Add(PlaneS(cd, side, s))
	sh.SketchCircles.AddByCenterRadius(VS(sh, side, s, xh, no), 0.105)
	Ext(cd, sh, PartFeatureOperationEnum.kCutOperation, 10)
	SavePart(doc, name)
End Sub

' ---------- серво наклона ----------
' передний (правая гондола; для левой — копия со сдвигом −2·YN): корпус x 503…543, |y−YN| ≤ 19,25, z ZN−6…ZN+14,
' уши на стойках ложемента (y YN+7,25), вал x 513 вдоль +y, качалка R10 к −x
' ред. 7: макет мотора Hobbywing V6215 (Ø68,7 × 39,3) — цилиндр вдоль x
Sub MakeMotor(name As String, x0 As Double, x1 As Double, y As Double, z As Double)
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneX(cd, (x0 + x1) / 2))
	sk.SketchCircles.AddByCenterRadius(P2(sk, (x0 + x1) / 2, y, z), 68.7 / 20)
	Ext(cd, sk, Op(True), x1 - x0)
	SavePart(doc, name)
End Sub
Sub MakeTiltServoF(name As String)
	' ред. 7: KST X20-8.4-50 (40,5 × 21 × 38 + шлиц), вал +y на оси наклона (x 350, z ZN), уши y YN+7,5…+10, диск качалки 25T Ø20 (y +19,5…+23,5)
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Box(cd, 339.75, 380.25, YN - 19, YN + 19, ZN - 10.5, ZN + 10.5, Op(True))
	Box(cd, 333.25, 387.25, YN + 7.5, YN + 10, ZN - 10.5, ZN + 10.5, Op(False))
	CylY(cd, 350, YN + 19, YN + 19.5, ZN, 8, Op(False))
	CylY(cd, 350, YN + 19.5, YN + 23.5, ZN, 20, Op(False))
	SavePart(doc, name)
End Sub
' задний: корпус x 1430…1470, |y| ≤ 19,25, z ZB−39,5…ZB−19,5, уши на стойках узла V (y −7,25), вал x 1460 вдоль −y, качалка R20 вверх
Sub MakeTiltServoR(name As String)
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Box(cd, 1429.75, 1470.25, -19, 19, ZB - 40, ZB - 19, Op(True))      ' ред. 7: KST X20-8.4-50
	Box(cd, 1422, 1478, -9.75, -7.25, ZB - 34.5, ZB - 24.5, Op(False))
	CylY(cd, 1460, -21.5, -19.25, ZB - 29.5, 6, Op(False))
	' ред. 6.7: качалка R20 в положении «крейсер» под 45° назад-вверх (было вертикально вверх — механизм не доходил до висения, предел 63°).
	' Теперь качалка и рычаг R20 работают как параллелограмм: ход серво 90° = ход мотора 90°, отношение моментов 1,0, ошибка линейности < 1°.
	Rod(cd, 1460, -22.75, ZB - 29.5, 1460 + 23 * Math.Cos(Math.PI / 4), -22.75, ZB - 29.5 + 23 * Math.Sin(Math.PI / 4), 6, Op(False))
	SavePart(doc, name)
End Sub
End Class
