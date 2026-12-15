' VTOL tilt-tri, ред. 6.5 — печатное крыло (LW-ASA), профиль NACA 4412 (было 2412), плоскость хорд z 166,5 (центр профиля на оси штыка z 175).
' Консоль y 93…1500, NACA 4412, установка +2°, хорда 384 → 250. Разбивка под стол P1S:
'  передние части (носок … 39 % хорды) — с каналом гильзы Ø27 (y < 800) / лонжерона Ø20 (y > 800);
'  задние части (39 % … ЗК, в зоне элерона — до 74 %); элерон 75…100 % хорды, y 800…1450, 3 части.
' Между передними частями y 744…756 стоит силовая нервюра y = 750 (печатная, ASA).
' ред. 6.3: кассета серво элерона (рамка + крышка с креплением серво KST X15-1208 35,5×15×32,5) снизу у y 873…923,
'  торсион элерона Ø6×4 (канал Ø6,2 по 81,5 % хорды) связывает 3 части, кабанчик ASA на части 1,
'  канал провода серво (x 941 → 900), силовой канал Ø16 к гондоле (x 738, выход в гондолу через носок у y 724…740).
Class ThisRule
Private sb As New System.Text.StringBuilder
Private folder As String
Private stlFolder As String
Private files As New System.Collections.Generic.List(Of String)
Private Const FS As Double = 0.39     ' линия разъёма по хорде (через торец нервюры 750, x = 840)
Private Const FH As Double = 0.74     ' неподвижная часть до 74 %, элерон с 75 %

Sub Main()
	folder = System.IO.Path.Combine(System.Environment.GetFolderPath(System.Environment.SpecialFolder.DesktopDirectory), "VTOL", "1_Model")
	stlFolder = System.IO.Path.Combine(folder, "STL")
	System.IO.Directory.CreateDirectory(stlFolder)
	Dim fr() As Double = {93, 330, 570, 744, 756, 1004, 1252, 1500}
	Dim rr() As Double = {93, 330, 570, 800, 1004, 1252, 1500}
	Dim ai() As Double = {800, 1017, 1233, 1450}
	For Each side As Integer In New Integer() {1, -1}
		Dim sn As String = If(side > 0, "prav", "lev")
		Dim j As Integer = 1
		For k As Integer = 0 To fr.Length - 2
			If fr(k) = 744 Then Continue For
			Dim a As Double = fr(k), b As Double = fr(k + 1), sd As Integer = side, nm As String = "Krylo_" & sn & "_P" & j & "_perednyaya_LW-ASA"
			Safe(nm, Sub() MakePiece(sd, a, b, 0, nm))
			j += 1
		Next
		For k As Integer = 0 To rr.Length - 2
			Dim a As Double = rr(k), b As Double = rr(k + 1), sd As Integer = side, nm As String = "Krylo_" & sn & "_Z" & (k + 1) & "_zadnyaya_LW-ASA"
			Safe(nm, Sub() MakePiece(sd, a, b, 1, nm))
		Next
		For k As Integer = 0 To 2
			Dim a As Double = ai(k), b As Double = ai(k + 1), sd As Integer = side, nm As String = "Eleron_" & sn & "_" & (k + 1) & "_LW-ASA"
			Safe(nm, Sub() MakeAileron(sd, a, b, nm))
		Next
		Dim s3 As Integer = side
		Safe("Ramka servo " & sn, Sub() MakeServoFrame(s3, "Ramka_servo_elerona_" & sn & "_ASA"))
		Safe("Kryshka servo " & sn, Sub() MakeServoHatch(s3, "Kryshka_servo_elerona_" & sn & "_ASA"))
	Next
	Safe("Kabanchik", Sub() MakeHorn("Kabanchik_elerona_ASA"))
	Try
		Dim ap As String = System.IO.Path.Combine(folder, "VTOL_rev6_sborka.iam")
		Dim asm As AssemblyDocument = ThisApplication.Documents.Open(ap, True)
		Dim tg As TransientGeometry = ThisApplication.TransientGeometry
		Dim del As New System.Collections.Generic.List(Of ComponentOccurrence)
		For Each o As ComponentOccurrence In asm.ComponentDefinition.Occurrences
			If o.Name.StartsWith("Konsol_") Or o.Name.StartsWith("Krylo_") Or o.Name.StartsWith("Eleron_") Or o.Name.StartsWith("Ramka_servo") Or o.Name.StartsWith("Kryshka_servo") Or o.Name.StartsWith("Kabanchik_el") Then del.Add(o)
		Next
		For Each o As ComponentOccurrence In del
			o.Delete()
		Next
		For Each f As String In files
			Dim occ As ComponentOccurrence = asm.ComponentDefinition.Occurrences.Add(f, tg.CreateMatrix())
			occ.Grounded = True
		Next
		asm.Save()
		ThisApplication.ActiveView.Fit()
		sb.AppendLine("Сборка: консоли EPS заменены печатным крылом — OK")
	Catch ex As Exception
		sb.AppendLine("Сборка: ОШИБКА " & ex.Message)
	End Try
	MessageBox.Show(sb.ToString(), "VTOL ред. 6.5 — крыло")
End Sub

Function Cw(y As Double) As Double
	Return 384 - 134 * Math.Abs(y) / 1500
End Function
Function XLw(y As Double) As Double
	Return 796 - 0.25 * Cw(y)
End Function
Function XF(y As Double, f As Double) As Double
	Return XLw(y) + f * Cw(y)
End Function
' z точки средней линии на доле хорды xc (с установкой +2°)
Function ZCam(y As Double, xc As Double) As Double
	Dim c As Double = Cw(y)
	Dim yc As Double = If(xc < 0.4, 0.04 / 0.16 * (0.8 * xc - xc ^ 2), 0.04 / 0.36 * (0.2 + 0.8 * xc - xc ^ 2))
	Dim inc As Double = 2 * Math.PI / 180
	Return 166.5 + c * (-xc * Math.Sin(inc) + yc * Math.Cos(inc))
End Function
' многоугольник в плане (на плоскости z = 171,5) с вершинами (x, |y|), вырез/пересечение по всей толщине
Sub PlanCut(cd As PartComponentDefinition, side As Integer, xs() As Double, ys() As Double, op As PartFeatureOperationEnum)
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneZ(cd, 171.5))
	Dim zz(xs.Length - 1) As Double, yy(xs.Length - 1) As Double
	For i As Integer = 0 To xs.Length - 1
		zz(i) = 171.5 : yy(i) = side * ys(i)
	Next
	Poly(sk, xs, yy, zz)
	Ext(cd, sk, op, 140)
End Sub
' брус в координатах ЛА (y — модуль, с учётом борта)
Sub BoxW(cd As PartComponentDefinition, side As Integer, x0 As Double, x1 As Double, y0 As Double, y1 As Double, z0 As Double, z1 As Double)
	Dim zc As Double = (z0 + z1) / 2
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneZ(cd, zc))
	sk.SketchLines.AddAsTwoPointRectangle(P2(sk, x0, side * y0, zc), P2(sk, x1, side * y1, zc))
	Ext(cd, sk, PartFeatureOperationEnum.kCutOperation, z1 - z0)
End Sub
Sub CylY(cd As PartComponentDefinition, side As Integer, x As Double, z As Double, d As Double, y0 As Double, y1 As Double)
	Dim ym As Double = (y0 + y1) / 2
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneY(cd, side * ym))
	sk.SketchCircles.AddByCenterRadius(P2(sk, x, side * ym, z), d / 20)
	Ext(cd, sk, PartFeatureOperationEnum.kCutOperation, y1 - y0)
End Sub
Sub CylX(cd As PartComponentDefinition, side As Integer, xc As Double, y As Double, z As Double, d As Double, L As Double)
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneX(cd, xc))
	sk.SketchCircles.AddByCenterRadius(P2(sk, xc, side * y, z), d / 20)
	Ext(cd, sk, PartFeatureOperationEnum.kCutOperation, L)
End Sub
' слот CA-петли 1,2 × 20 на линии шарнира (по средней линии)
Sub HingeSlot(cd As PartComponentDefinition, side As Integer, y As Double, x0 As Double, x1 As Double)
	Dim zh As Double = ZCam(y, 0.745)
	BoxW(cd, side, x0, x1, y - 10, y + 10, zh - 0.6, zh + 0.6)
End Sub

Sub MakePiece(side As Integer, ya As Double, yb As Double, piece As Integer, name As String)
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim oc As ObjectCollection = ThisApplication.TransientObjects.CreateObjectCollection()
	oc.Add(WingProfile(cd, ya, side))
	oc.Add(WingProfile(cd, yb, side))
	cd.Features.LoftFeatures.Add(cd.Features.LoftFeatures.CreateLoftDefinition(oc, PartFeatureOperationEnum.kNewBodyOperation))
	If piece = 0 Then
		PlanCut(cd, side, New Double() {XF(ya, FS), XF(yb, FS), 1300, 1300}, New Double() {ya - 1, yb + 1, yb + 1, ya - 1}, PartFeatureOperationEnum.kCutOperation)
		' канал гильзы Ø27 (y < 800) и лонжерона Ø20 (y > 800)
		If ya < 800 Then CylY(cd, side, 796, 175, 27.2, ya - 1, Math.Min(yb, 800) + 0.01)
		If yb > 800 Then CylY(cd, side, 796, 175, 20.2, Math.Max(ya, 800) - 0.01, yb + 1)
		' ред. 6.3: силовой канал Ø16 (2 × 10 AWG + сигналы гондолы) от корня до y 740, выход в гондолу через носок
		If ya < 740 Then CylY(cd, side, 738, 170, 16.2, ya - 1, Math.Min(yb, 740) + 0.01)
		If ya < 740 And yb > 724 Then BoxW(cd, side, 690, 746, 724, 740, 161, 177)
		' у нервюры y = 750: ступица Ø34, труба гондолы Ø20, стакан Ø28
		If yb >= 729 And ya <= 771 Then
			CylY(cd, side, 796, 175, 34.4, 729.5, 770.5)
			CylX(cd, side, 740, 750, 154.5, 20.4, 80)
			CylX(cd, side, 763, 750, 154.5, 28.4, 36)
		End If
	Else
		PlanCut(cd, side, New Double() {500, 500, XF(yb, FS), XF(ya, FS)}, New Double() {ya - 1, yb + 1, yb + 1, ya - 1}, PartFeatureOperationEnum.kCutOperation)
		' зона элерона: неподвижная часть до 74 % хорды
		Dim e0 As Double = Math.Max(ya, 800), e1 As Double = Math.Min(yb, 1450)
		If e1 > e0 Then
			Dim xa0 As Double = XF(800, FH) + (XF(1450, FH) - XF(800, FH)) * (e0 - 800) / 650
			Dim xa1 As Double = XF(800, FH) + (XF(1450, FH) - XF(800, FH)) * (e1 - 800) / 650
			PlanCut(cd, side, New Double() {xa0, xa1, 1300, 1300}, New Double() {e0, e1, e1, e0}, PartFeatureOperationEnum.kCutOperation)
			For Each ys As Double In New Double() {865, 952, 1082, 1168, 1298, 1385}
				If ys - 10 >= ya And ys + 10 <= yb Then HingeSlot(cd, side, ys, XF(ys, FH) - 12, XF(ys, FH) + 1)
			Next
		End If
		' штифт крыла Ø10 в корне
		If ya < 100 Then CylY(cd, side, 915, 182, 10.1, ya - 1, 155)
		' ред. 6.3: канал провода серво элерона: корень → y 702 по x 941 (за бобышкой S4), перемычка, y 690 → рамка серво по x 900
		If ya < 702 Then CylY(cd, side, 941, 172, 6, ya - 1, Math.Min(yb, 702) + 0.01)
		If ya < 702 And yb > 690 Then BoxW(cd, side, 897, 944, 690, 702, 165.5, 175.5)
		If yb > 690 And ya < 874 Then CylY(cd, side, 900, 169, 6, Math.Max(ya, 690) - 0.01, Math.Min(yb, 874) + 0.01)
		' ниша кассеты серво элерона (снизу), рамка вклеивается с зазором 0,2
		If ya <= 873 And yb >= 924 Then
			BoxW(cd, side, 858.2, 919.4, 872.9, 923.6, ZLo(898, 889) - 15, ServoZh() + 17.7)
		End If
	End If
	SavePart(doc, name, True)
End Sub

' профиль элерона: верх ЗК → 0,80, клин к оси шарнира 0,75 (на средней линии), низ 0,80 → ЗК
Function CamPt(sk As PlanarSketch, xc As Double, c As Double, xle As Double, y As Double) As Point2d
	Dim yc As Double = If(xc < 0.4, 0.04 / 0.16 * (0.8 * xc - xc ^ 2), 0.04 / 0.36 * (0.2 + 0.8 * xc - xc ^ 2))
	Dim inc As Double = 2 * Math.PI / 180
	Return P2(sk, xle + c * (xc * Math.Cos(inc) + yc * Math.Sin(inc)), y, 166.5 + c * (-xc * Math.Sin(inc) + yc * Math.Cos(inc)))
End Function
Function AilProfile(cd As PartComponentDefinition, yAbs As Double, side As Integer) As Profile
	Dim y As Double = side * yAbs
	Dim c As Double = Cw(yAbs), xle As Double = XLw(yAbs)
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneY(cd, y))
	Dim tob As TransientObjects = ThisApplication.TransientObjects
	Dim n As Integer = 8
	Dim up As ObjectCollection = tob.CreateObjectCollection()
	For k As Integer = 0 To n
		up.Add(AirPt(sk, 1 - 0.2 * k / n, True, c, xle, y))
	Next
	Dim s1 As SketchSpline = sk.SketchSplines.Add(up)
	Dim l1 As SketchLine = sk.SketchLines.AddByTwoPoints(s1.EndSketchPoint, CamPt(sk, 0.75, c, xle, y))
	Dim l2 As SketchLine = sk.SketchLines.AddByTwoPoints(l1.EndSketchPoint, AirPt(sk, 0.8, False, c, xle, y))
	Dim lo As ObjectCollection = tob.CreateObjectCollection()
	lo.Add(l2.EndSketchPoint)
	For k As Integer = n - 1 To 1 Step -1
		lo.Add(AirPt(sk, 1 - 0.2 * k / n, False, c, xle, y))
	Next
	lo.Add(s1.StartSketchPoint)
	sk.SketchSplines.Add(lo)
	Return sk.Profiles.AddForSolid()
End Function
Sub MakeAileron(side As Integer, ya As Double, yb As Double, name As String)
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim oc As ObjectCollection = ThisApplication.TransientObjects.CreateObjectCollection()
	oc.Add(AilProfile(cd, ya + 1, side))
	oc.Add(AilProfile(cd, yb - 1, side))
	cd.Features.LoftFeatures.Add(cd.Features.LoftFeatures.CreateLoftDefinition(oc, PartFeatureOperationEnum.kNewBodyOperation))
	For Each ys As Double In New Double() {865, 952, 1082, 1168, 1298, 1385}
		If ys - 10 >= ya And ys + 10 <= yb Then HingeSlot(cd, side, ys, XF(ys, 0.75) - 1, XF(ys, 0.75) + 12)
	Next
	' ред. 6.3: канал торсиона Ø6×4 (Ø6,2) по 81,5 % хорды через все 3 части
	SlantCylY(cd, side, ya - 1, yb + 1, 6.2, 0.815)
	' паз кабанчика 3,1 × (84,5…90 % хорды) × 5 мм снизу, в плоскости качалки серво y 915
	If ya <= 913 And yb >= 917 Then
		Dim x84 As Double = XF(915, 0.845), x90 As Double = XF(915, 0.9)
		BoxW(cd, side, x84 - 0.1, x90 + 0.1, 913.45, 916.55, Math.Min(ZLo(915, x84), ZLo(915, x90)) - 10, HornTop())
	End If
	SavePart(doc, name, True)
End Sub

' ---------- ред. 6.3: кассета серво элерона ----------
' серво KST X15-1208 (35,5 × 15 × 32,5): лежит на крышке, вал вдоль размаха наружу, качалка 24 мм вниз через прорезь крышки
' корпус x 871…906,5, |y| 878…910,5, вал x 897, z = zh + 7,5; плоскость качалки |y| 912…917; уши на стойках крышки (|y| 898…902)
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
' внутренняя плоскость крышки: самая высокая точка нижней поверхности под крышкой + 1,6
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
Sub BoxO(cd As PartComponentDefinition, side As Integer, x0 As Double, x1 As Double, y0 As Double, y1 As Double, z0 As Double, z1 As Double, op As PartFeatureOperationEnum)
	Dim zc As Double = (z0 + z1) / 2
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneZ(cd, zc))
	sk.SketchLines.AddAsTwoPointRectangle(P2(sk, x0, side * y0, zc), P2(sk, x1, side * y1, zc))
	Ext(cd, sk, op, z1 - z0)
End Sub
Sub CylZ(cd As PartComponentDefinition, side As Integer, x As Double, yAbs As Double, zc As Double, d As Double, L As Double, op As PartFeatureOperationEnum)
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneZ(cd, zc))
	sk.SketchCircles.AddByCenterRadius(P2(sk, x, side * yAbs, zc), d / 20)
	Ext(cd, sk, op, L)
End Sub
' наклонный цилиндр вдоль размаха: ось по доле хорды f на средней линии, от |y| = ya до yb (лофт двух окружностей)
Sub SlantCylY(cd As PartComponentDefinition, side As Integer, ya As Double, yb As Double, d As Double, f As Double)
	Dim oc As ObjectCollection = ThisApplication.TransientObjects.CreateObjectCollection()
	For Each yy As Double In New Double() {ya, yb}
		Dim sk As PlanarSketch = cd.Sketches.Add(PlaneY(cd, side * yy))
		sk.SketchCircles.AddByCenterRadius(P2(sk, XF(yy, f), side * yy, ZCam(yy, f)), d / 20)
		oc.Add(sk.Profiles.AddForSolid())
	Next
	cd.Features.LoftFeatures.Add(cd.Features.LoftFeatures.CreateLoftDefinition(oc, PartFeatureOperationEnum.kCutOperation))
End Sub
Sub WingClip(cd As PartComponentDefinition, side As Integer, ya As Double, yb As Double)
	Dim oc As ObjectCollection = ThisApplication.TransientObjects.CreateObjectCollection()
	oc.Add(WingProfile(cd, ya, side))
	oc.Add(WingProfile(cd, yb, side))
	cd.Features.LoftFeatures.Add(cd.Features.LoftFeatures.CreateLoftDefinition(oc, PartFeatureOperationEnum.kIntersectOperation))
End Sub
Sub MakeServoFrame(side As Integer, name As String)
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim zh As Double = ServoZh(), zb As Double = ZLo(898, 889) - 12
	BoxO(cd, side, 858.4, 919.2, 873.1, 923.4, zb, zh + 17.5, PartFeatureOperationEnum.kNewBodyOperation)
	BoxO(cd, side, 860.6, 917, 875.3, 921.2, zb - 1, zh + 16, PartFeatureOperationEnum.kCutOperation)
	' упоры крышки с отверстиями под винты M2
	BoxO(cd, side, 860.4, 866.6, 879, 893, zh, zh + 4, PartFeatureOperationEnum.kJoinOperation)
	BoxO(cd, side, 911, 917.2, 879, 893, zh, zh + 4, PartFeatureOperationEnum.kJoinOperation)
	WingClip(cd, side, 870, 926)
	CylZ(cd, side, 863.6, 886, zh + 2, 1.7, 6, PartFeatureOperationEnum.kCutOperation)
	CylZ(cd, side, 914, 886, zh + 2, 1.7, 6, PartFeatureOperationEnum.kCutOperation)
	CylY(cd, side, 900, 169, 6.4, 872, 876.5)    ' вывод провода серво в канал
	SavePart(doc, name, True)
End Sub
Sub MakeServoHatch(side As Integer, name As String)
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim zh As Double = ServoZh(), zb As Double = ZLo(898, 889) - 12
	BoxO(cd, side, 860.8, 916.8, 875.5, 921, zb, zh, PartFeatureOperationEnum.kNewBodyOperation)
	WingClip(cd, side, 870, 926)
	' стойки под уши серво (ред. 6.5: отверстия Ø2,0 под саморезы M2,5 — в модели)
	BoxO(cd, side, 864.8, 870.6, 895, 902, zh - 0.5, zh + 15.5, PartFeatureOperationEnum.kJoinOperation)   ' ред. 6.5: стойки 7 мм (было 4)
	BoxO(cd, side, 906.9, 912.8, 895, 902, zh - 0.5, zh + 15.5, PartFeatureOperationEnum.kJoinOperation)
	' прорезь качалки и отверстия M2
	BoxO(cd, side, 886, 908, 911, 919, zb - 1, zh + 1, PartFeatureOperationEnum.kCutOperation)
	CylZ(cd, side, 863.6, 886, zh, 2.4, 30, PartFeatureOperationEnum.kCutOperation)
	CylZ(cd, side, 914, 886, zh, 2.4, 30, PartFeatureOperationEnum.kCutOperation)
	' ред. 6.5: готовые отверстия Ø2,0 под саморезы M2,5 ушей серво (вдоль размаха, на высоте оси корпуса)
	CylY(cd, side, 867.7, zh + 7.5, 2.0, 893, 904)
	CylY(cd, side, 909.85, zh + 7.5, 2.0, 893, 904)
	SavePart(doc, name, True)
End Sub
' кабанчик элерона ASA 3 мм: язычок в паз (84,5…90 % хорды), отверстие Ø2,1 под шарниром на уровне конца качалки
Sub MakeHorn(name As String)
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim x84 As Double = XF(915, 0.845), x90 As Double = XF(915, 0.9)
	Dim zA As Double = ZLo(915, x84), zB As Double = ZLo(915, x90), zt As Double = HornTop()
	Dim xh As Double = XF(915, 0.745), zo As Double = ServoZh() + 7.5 - 24
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneY(cd, 915))
	Dim xs() As Double = {x90, x84, x84, xh - 4.5, xh - 4.5, xh - 1.5, xh + 3, x90}
	Dim zs() As Double = {zt - 0.2, zt - 0.2, zA - 1, zo + 2.5, zo - 2, zo - 4.5, zo - 4.5, zB - 1}
	Dim ys(7) As Double
	For i As Integer = 0 To 7 : ys(i) = 915 : Next
	Poly(sk, xs, ys, zs)
	Ext(cd, sk, PartFeatureOperationEnum.kNewBodyOperation, 3)
	Dim sh As PlanarSketch = cd.Sketches.Add(PlaneY(cd, 915))
	sh.SketchCircles.AddByCenterRadius(P2(sh, xh, 915, zo), 0.105)
	Ext(cd, sh, PartFeatureOperationEnum.kCutOperation, 10)
	SavePart(doc, name, True)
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


' ---------- профиль консоли: NACA 4412 (острая ЗК), корень y = 90, законцовка y = 1500 ----------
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
End Class
