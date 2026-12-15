' VTOL tilt-tri, ред. 7.4 (13.11.2026: бобышки узла V Ø32, гнёзда в корне панелей Ø32,6 — прочность) — V-оперение для печати (LW-ASA): панели 44° вверх, NACA 0010, хорда 410 → 290, длина 650, лонжерон Ø16×1.
' Каждая панель: 3 сегмента неподвижной части (0…70 % хорды) + 3 сегмента руля (71…100 %), лонжерон Ø16×1 по 25 % хорды,
' гнёзда под бобышки узла V-оперения в корне, штифт Ø6 (60 % хорды), ниша серво, слоты CA-петель. Каждая деталь — .ipt + STL.
' ред. 6.3: кассета серво (рамка + крышка, серво KST X15-1208 лежит, вал вдоль размаха, качалка 24 мм наружу по +n),
'  торсион руля Ø6×4 (канал Ø6,2 по 79 % хорды) через 3 части, паз и кабанчик на руле 1, провод Ø6 (x 1415, n 5) к корню.
' ред. 7.3 (AVL 12.11.2026): установка панелей −2° (носок к −n) поворотом вокруг оси лонжерона (x 1352,5, n 0) —
'  в крейсере 20 м/с руль высоты −2,3° вместо −4,8°. Узел V (гнёзда штифтов и канал провода) строится здесь же.
'  Срез корня руля 1: s < 24 + 0,44·(x − x шарнира) (было 16) — рули не встречаются до 33° вверх;
'  корневые сегменты обрезаны по |y| ≥ 1 мм (раньше левая и правая панели над балкой пересекались на 1 мм).
'  Повторный запуск безопасен: прежние V-детали и узел V удаляются из открытой сборки.
Class ThisRule
Private sb As New System.Text.StringBuilder
Private folder As String
Private stlFolder As String
Private files As New System.Collections.Generic.List(Of String)
Private Const ZB As Double = 160.0
Private Const ANG As Double = 44.0      ' ред. 6.4: 44° (было 40°) — путевая устойчивость
Private Const S0 As Double = 12.5        ' корень по поверхности балки
Private Const SL As Double = 650.0      ' ред. 6.4: 650 (было 530) — запас продольной устойчивости
Private Const XQ As Double = 1352.5      ' линия 25 % хорд (прямая)
Private Const XPIN As Double = 1496.0    ' штифт Ø6
Private Const XSERVO As Double = 1440.0  ' ниша серво (≈45 % хорды у корня)
Private Const INC As Double = -2.0      ' ред. 7.3: установка панелей V относительно оси лонжерона, град (− = носок к −n)

Sub Main()
	folder = System.IO.Path.Combine(System.Environment.GetFolderPath(System.Environment.SpecialFolder.DesktopDirectory), "VTOL", "1_Model")
	stlFolder = System.IO.Path.Combine(folder, "STL")
	System.IO.Directory.CreateDirectory(stlFolder)
	Safe("Очистка сборки", Sub() ClearAsm())
	Dim segs() As Double = {19, 233.5, 448, 662.5}
	For Each side As Integer In New Integer() {1, -1}
		Dim sn As String = If(side > 0, "prav", "lev")
		For k As Integer = 0 To 2
			Dim kk As Integer = k, sd As Integer = side, nm As String = sn
			Safe("VT " & sn & " " & k, Sub() MakeSeg(sd, kk, segs(kk), segs(kk + 1), False, "V_" & nm & "_" & (kk + 1) & "_nepodv_LW-ASA"))
			Safe("VR " & sn & " " & k, Sub() MakeSeg(sd, kk, segs(kk), segs(kk + 1), True, "V_" & nm & "_" & (kk + 1) & "_rul_LW-ASA"))
		Next
		Dim s2 As Integer = side
		Safe("Spar " & sn, Sub() MakeSpar(s2, "Lonzheron_V_D16x1_L624_" & sn))
		Safe("Ramka V " & sn, Sub() MakeVFrame(s2, "Ramka_servo_V_" & sn & "_ASA"))
		Safe("Kryshka V " & sn, Sub() MakeVHatch(s2, "Kryshka_servo_V_" & sn & "_ASA"))
	Next
	Safe("Kabanchik V", Sub() MakeVHorn("Kabanchik_V_ASA"))
	Safe("Uzel V", Sub() MakeVNode())              ' ред. 7.3: гнёзда штифтов и канал провода — под установку −2°
	Try
		Dim asm As AssemblyDocument = GetAsm(True)
		Dim tg As TransientGeometry = ThisApplication.TransientGeometry
		DelV(asm)
		For Each f As String In files
			Dim occ As ComponentOccurrence = asm.ComponentDefinition.Occurrences.Add(f, tg.CreateMatrix())
			occ.Grounded = True
		Next
		asm.Save()
		ThisApplication.ActiveView.Fit()
		sb.AppendLine("Сборка дополнена: OK")
	Catch ex As Exception
		sb.AppendLine("Сборка: ОШИБКА " & ex.Message)
	End Try
	MessageBox.Show(sb.ToString(), "VTOL ред. 7.3 — V-оперение (установка −2°)")
End Sub

' ---------- геометрия панели ----------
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
' точка модели (мм) панели: s — вдоль размаха панели, x — глобальный x, n — по нормали к панели
' ред. 7.3: поворот сечения на угол установки INC вокруг оси лонжерона (x = XQ, n = 0)
Sub RotXN(x As Double, n As Double, ByRef xr As Double, ByRef nr As Double)
	Dim i As Double = INC * Math.PI / 180
	Dim dx As Double = x - XQ
	xr = XQ + dx * Math.Cos(i) + n * Math.Sin(i)
	nr = -dx * Math.Sin(i) + n * Math.Cos(i)
End Sub
' единичные векторы панели после поворота: x' и n'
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
' рабочая плоскость, перпендикулярная размаху панели, на станции s
Function PlaneS(cd As PartComponentDefinition, side As Integer, s As Double) As WorkPlane
	Dim a As Double = ANG * Math.PI / 180
	Dim tg As TransientGeometry = ThisApplication.TransientGeometry
	Dim wp As WorkPlane = cd.WorkPlanes.AddFixed(VP(side, s, XQ, 0), UX(side), UNn(side))
	wp.Visible = False
	Return wp
End Function
' плоскость, параллельная панели (оси x и размах), смещённая на n
Function PlaneN(cd As PartComponentDefinition, side As Integer, n As Double) As WorkPlane
	Dim a As Double = ANG * Math.PI / 180
	Dim tg As TransientGeometry = ThisApplication.TransientGeometry
	Dim wp As WorkPlane = cd.WorkPlanes.AddFixed(VP(side, 0, XQ, n), UX(side), tg.CreateUnitVector(0, side * Math.Cos(a), Math.Sin(a)))
	wp.Visible = False
	Return wp
End Function

' сечение: rudder = False — неподвижная часть 0…0,70 (плоский торец), True — руль 0,71…1 (клиновой носок)
Function SecProfile(cd As PartComponentDefinition, side As Integer, s As Double, rudder As Boolean) As Profile
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneS(cd, side, s))
	Dim c As Double = Ch(s), xl As Double = Xle(s)
	Dim tob As TransientObjects = ThisApplication.TransientObjects
	If Not rudder Then
		Dim n As Integer = 20
		Dim up As ObjectCollection = tob.CreateObjectCollection()
		For k As Integer = n To 0 Step -1
			Dim xc As Double = 0.7 * (1 - Math.Cos(Math.PI / 2 * k / n))
			up.Add(VS(sk, side, s, xl + xc * c, Yt(xc) * c))
		Next
		Dim s1 As SketchSpline = sk.SketchSplines.Add(up)
		Dim lo As ObjectCollection = tob.CreateObjectCollection()
		lo.Add(s1.EndSketchPoint)
		For k As Integer = 1 To n
			Dim xc As Double = 0.7 * (1 - Math.Cos(Math.PI / 2 * k / n))
			lo.Add(VS(sk, side, s, xl + xc * c, -Yt(xc) * c))
		Next
		Dim s2 As SketchSpline = sk.SketchSplines.Add(lo)
		sk.SketchLines.AddByTwoPoints(s2.EndSketchPoint, s1.StartSketchPoint)
	Else
		Dim n As Integer = 10
		Dim up As ObjectCollection = tob.CreateObjectCollection()
		For k As Integer = 0 To n
			Dim xc As Double = 1 - 0.24 * k / n
			up.Add(VS(sk, side, s, xl + xc * c, Yt(xc) * c))
		Next
		Dim s1 As SketchSpline = sk.SketchSplines.Add(up)
		Dim l1 As SketchLine = sk.SketchLines.AddByTwoPoints(s1.EndSketchPoint, VS(sk, side, s, xl + 0.71 * c, 0))
		Dim l2 As SketchLine = sk.SketchLines.AddByTwoPoints(l1.EndSketchPoint, VS(sk, side, s, xl + 0.76 * c, -Yt(0.76) * c))
		Dim lo As ObjectCollection = tob.CreateObjectCollection()
		lo.Add(l2.EndSketchPoint)
		For k As Integer = n - 1 To 1 Step -1
			Dim xc As Double = 1 - 0.24 * k / n
			lo.Add(VS(sk, side, s, xl + xc * c, -Yt(xc) * c))
		Next
		lo.Add(s1.StartSketchPoint)
		sk.SketchSplines.Add(lo)
	End If
	Return sk.Profiles.AddForSolid()
End Function

' цилиндр вдоль размаха панели: центр (x, n), от sa до sb
Sub CylS(cd As PartComponentDefinition, side As Integer, x As Double, n As Double, d As Double, sa As Double, sb As Double, op As PartFeatureOperationEnum)
	Dim sm As Double = (sa + sb) / 2
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneS(cd, side, sm))
	sk.SketchCircles.AddByCenterRadius(VS(sk, side, sm, x, n), d / 20)
	Ext(cd, sk, op, sb - sa)
End Sub
' прямоугольник в плоскости сечения (x0…x1, n0…n1) на станции s, выдавлен вдоль размаха на L
Sub SlotS(cd As PartComponentDefinition, side As Integer, s As Double, x0 As Double, x1 As Double, n0 As Double, n1 As Double, L As Double)
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneS(cd, side, s))
	sk.SketchLines.AddAsTwoPointRectangle(VS(sk, side, s, x0, n0), VS(sk, side, s, x1, n1))
	Ext(cd, sk, PartFeatureOperationEnum.kCutOperation, L)
End Sub

Sub MakeSeg(side As Integer, k As Integer, sa As Double, sb As Double, rudder As Boolean, name As String)
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim oc As ObjectCollection = ThisApplication.TransientObjects.CreateObjectCollection()
	oc.Add(SecProfile(cd, side, sa, rudder))
	oc.Add(SecProfile(cd, side, sb, rudder))
	cd.Features.LoftFeatures.Add(cd.Features.LoftFeatures.CreateLoftDefinition(oc, PartFeatureOperationEnum.kNewBodyOperation))
	' слоты CA-петель 1,2 × 20, глубина 12 — по два на сегмент
	For Each f As Double In New Double() {0.3, 0.7}
		Dim s As Double = sa + (sb - sa) * f
		Dim xh As Double = Xle(s) + 0.7 * Ch(s)
		If Not rudder Then
			SlotS(cd, side, s, xh - 12, xh + 1, -0.6, 0.6, 20)
		Else
			Dim xr As Double = Xle(s) + 0.71 * Ch(s)
			SlotS(cd, side, s, xr - 1, xr + 12, -0.6, 0.6, 20)
		End If
	Next
	If Not rudder Then
		CylS(cd, side, XQ, 0, 16.2, sa - 1, sb + 1, PartFeatureOperationEnum.kCutOperation)   ' канал лонжерона Ø16
		If k = 0 Then
			CylS(cd, side, XQ, 0, 32.6, sa - 1, 49.5, PartFeatureOperationEnum.kCutOperation)      ' гнездо бобышки лонжерона
			CylS(cd, side, XPIN, 0, 14.6, sa - 1, 37.5, PartFeatureOperationEnum.kCutOperation)    ' гнездо бобышки штифта
			CylS(cd, side, XPIN, 0, 6.1, 37, 85, PartFeatureOperationEnum.kCutOperation)           ' штифт Ø6
			' ред. 6.3: ниша кассеты серво (открыта на +n), канал провода Ø6 к корню
			Dim nh As Double = VNh()
			BoxV(cd, side, 1392.15, 1453.35, 84.9, 135.6, nh - 17.7, 45, PartFeatureOperationEnum.kCutOperation)
			CylS(cd, side, 1415, 5, 6, sa - 1, 86, PartFeatureOperationEnum.kCutOperation)
		End If
	Else
		' ред. 6.3: торсион руля Ø6×4, паз кабанчика на руле 1
		SlantCylS(cd, side, sa - 1, sb + 1, 6.2, 0.79)
		If k = 0 Then
			Dim c As Double = Ch(126.5), xl As Double = Xle(126.5)
			BoxV(cd, side, xl + 0.82 * c - 0.1, xl + 0.88 * c + 0.1, 124.95, 128.05, NOut(xl + 0.88 * c, 126.5) - 4.7, 30, PartFeatureOperationEnum.kCutOperation)
			' ред. 6.6: срез корня руля s < 16 + 0,44·(x − x шарнира) — правый и левый рули не встречаются
			' при отклонении вверх до ~33° (было ~9°); зазор при 30° — 7,9 мм
			Dim xh0 As Double = Xle(sa) + 0.705 * Ch(sa), x1 As Double = Xle(sa) + Ch(sa) + 5
			Dim x0 As Double = xh0 + (sa - 24) / 0.44     ' ред. 7.3: 24 (было 16) — с установкой −2° корни рулей ближе друг к другу
			Dim qx() As Double = {x0, x0, x1, x1}
			Dim qs() As Double = {sa - 5, sa, 24 + 0.44 * (x1 - xh0), sa - 5}
			Dim skc As PlanarSketch = cd.Sketches.Add(PlaneN(cd, side, 0))
			Dim lf As SketchLine = Nothing, lp As SketchLine = Nothing
			For i As Integer = 0 To 3
				Dim j As Integer = (i + 1) Mod 4
				Dim ln As SketchLine
				If i = 0 Then
					ln = skc.SketchLines.AddByTwoPoints(VS(skc, side, qs(0), qx(0), 0), VS(skc, side, qs(1), qx(1), 0))
					lf = ln
				ElseIf j = 0 Then
					ln = skc.SketchLines.AddByTwoPoints(lp.EndSketchPoint, lf.StartSketchPoint)
				Else
					ln = skc.SketchLines.AddByTwoPoints(lp.EndSketchPoint, VS(skc, side, qs(j), qx(j), 0))
				End If
				lp = ln
			Next
			Ext(cd, skc, PartFeatureOperationEnum.kCutOperation, 120)
		End If
	End If
	If k = 0 Then CutMid(cd, side)  ' ред. 7.3: зазор 2 мм между левой и правой панелью над балкой
	SavePart(doc, name, True)
End Sub
' ред. 7.3: срезать всё, что ближе 1 мм к плоскости симметрии или за ней (side·y < 1), x 1150…1800, z 120…320
Sub CutMid(cd As PartComponentDefinition, side As Integer)
	Dim yc As Double = -side * 19
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneY(cd, yc))
	sk.SketchLines.AddAsTwoPointRectangle(P2(sk, 1150, yc, 120), P2(sk, 1800, yc, 320))
	Ext(cd, sk, PartFeatureOperationEnum.kCutOperation, 40)
End Sub

' ---------- ред. 6.3: кассета серво V-оперения ----------
' серво KST X15-1208: корпус x 1405…1440,5, s 90…122,5, n nh−15…nh; вал x 1431, n = nh − 7,5; качалка 24 мм по +n в плоскости s 124…129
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
' брус в координатах панели (x, s, n)
Sub BoxV(cd As PartComponentDefinition, side As Integer, x0 As Double, x1 As Double, s0 As Double, s1 As Double, n0 As Double, n1 As Double, op As PartFeatureOperationEnum)
	Dim nm As Double = (n0 + n1) / 2
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneN(cd, side, nm))
	sk.SketchLines.AddAsTwoPointRectangle(VS(sk, side, s0, x0, nm), VS(sk, side, s1, x1, nm))
	Ext(cd, sk, op, n1 - n0)
End Sub
Sub CylN(cd As PartComponentDefinition, side As Integer, x As Double, s As Double, nc As Double, d As Double, L As Double)
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneN(cd, side, nc))
	sk.SketchCircles.AddByCenterRadius(VS(sk, side, s, x, nc), d / 20)
	Ext(cd, sk, PartFeatureOperationEnum.kCutOperation, L)
End Sub
' наклонный цилиндр вдоль размаха панели по доле хорды f (n = 0)
Sub SlantCylS(cd As PartComponentDefinition, side As Integer, sa As Double, sb As Double, d As Double, f As Double)
	Dim oc As ObjectCollection = ThisApplication.TransientObjects.CreateObjectCollection()
	For Each ss As Double In New Double() {sa, sb}
		Dim sk As PlanarSketch = cd.Sketches.Add(PlaneS(cd, side, ss))
		sk.SketchCircles.AddByCenterRadius(VS(sk, side, ss, Xle(ss) + f * Ch(ss), 0), d / 20)
		oc.Add(sk.Profiles.AddForSolid())
	Next
	cd.Features.LoftFeatures.Add(cd.Features.LoftFeatures.CreateLoftDefinition(oc, PartFeatureOperationEnum.kCutOperation))
End Sub
Sub PanelClip(cd As PartComponentDefinition, side As Integer, sa As Double, sb As Double)
	Dim oc As ObjectCollection = ThisApplication.TransientObjects.CreateObjectCollection()
	oc.Add(SecProfile(cd, side, sa, False))
	oc.Add(SecProfile(cd, side, sb, False))
	cd.Features.LoftFeatures.Add(cd.Features.LoftFeatures.CreateLoftDefinition(oc, PartFeatureOperationEnum.kIntersectOperation))
End Sub
Sub MakeVFrame(side As Integer, name As String)
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim nh As Double = VNh()
	BoxV(cd, side, 1392.35, 1453.15, 85.1, 135.4, nh - 17.5, nh + 12, PartFeatureOperationEnum.kNewBodyOperation)
	BoxV(cd, side, 1394.55, 1450.95, 87.3, 133.2, nh - 16, nh + 13, PartFeatureOperationEnum.kCutOperation)
	BoxV(cd, side, 1394.35, 1400.55, 91, 105, nh - 4, nh, PartFeatureOperationEnum.kJoinOperation)
	BoxV(cd, side, 1444.95, 1451.15, 91, 105, nh - 4, nh, PartFeatureOperationEnum.kJoinOperation)
	PanelClip(cd, side, 84, 137)
	CylN(cd, side, 1397.55, 98, nh - 2, 1.7, 6)
	CylN(cd, side, 1447.95, 98, nh - 2, 1.7, 6)
	CylS(cd, side, 1415, 5, 6.4, 84, 88.5, PartFeatureOperationEnum.kCutOperation)
	SavePart(doc, name, True)
End Sub
Sub MakeVHatch(side As Integer, name As String)
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim nh As Double = VNh()
	BoxV(cd, side, 1394.75, 1450.75, 87.5, 133, nh, nh + 12, PartFeatureOperationEnum.kNewBodyOperation)
	PanelClip(cd, side, 84, 137)
	BoxV(cd, side, 1398.75, 1404.6, 106, 114, nh - 15.5, nh + 0.5, PartFeatureOperationEnum.kJoinOperation)   ' ред. 6.5: стойки 8 мм (было 4)
	BoxV(cd, side, 1440.9, 1446.75, 106, 114, nh - 15.5, nh + 0.5, PartFeatureOperationEnum.kJoinOperation)
	BoxV(cd, side, 1420, 1442, 123, 131, nh - 1, nh + 13, PartFeatureOperationEnum.kCutOperation)
	CylN(cd, side, 1397.55, 98, nh, 2.4, 30)
	CylN(cd, side, 1447.95, 98, nh, 2.4, 30)
	' ред. 6.5: готовые отверстия Ø2,0 под саморезы M2,5 ушей серво (вдоль размаха панели, по оси корпуса n = nh − 7,5)
	CylS(cd, side, 1401.675, nh - 7.5, 2.0, 104, 116, PartFeatureOperationEnum.kCutOperation)
	CylS(cd, side, 1443.825, nh - 7.5, 2.0, 104, 116, PartFeatureOperationEnum.kCutOperation)
	SavePart(doc, name, True)
End Sub
' кабанчик руля ASA 3 мм (s 125…128): язычок в паз 82…88 % хорды, отверстие Ø2,1 над осью шарнира (70,5 %) на высоте конца качалки
Sub MakeVHorn(name As String)
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim s As Double = 126.5, c As Double = Ch(126.5), xl As Double = Xle(126.5)
	Dim x82 As Double = xl + 0.82 * c, x88 As Double = xl + 0.88 * c, xh As Double = xl + 0.705 * c
	Dim nA As Double = NOut(x82, s), nB As Double = NOut(x88, s), nI As Double = nB - 4.5
	Dim no As Double = VNh() - 7.5 + 24
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneS(cd, 1, s))
	Dim xs() As Double = {x88, x82, x82, xh - 4.5, xh - 4.5, xh - 1.5, xh + 3, x88}
	Dim ns() As Double = {nI, nI, nA + 1, no - 2.5, no + 2, no + 4.5, no + 4.5, nB + 1}
	Dim first As SketchLine = Nothing, prev As SketchLine = Nothing
	For i As Integer = 0 To 7
		Dim j As Integer = (i + 1) Mod 8
		Dim ln As SketchLine
		If prev Is Nothing Then
			ln = sk.SketchLines.AddByTwoPoints(VS(sk, 1, s, xs(i), ns(i)), VS(sk, 1, s, xs(j), ns(j)))
			first = ln
		ElseIf j = 0 Then
			ln = sk.SketchLines.AddByTwoPoints(prev.EndSketchPoint, first.StartSketchPoint)
		Else
			ln = sk.SketchLines.AddByTwoPoints(prev.EndSketchPoint, VS(sk, 1, s, xs(j), ns(j)))
		End If
		prev = ln
	Next
	Ext(cd, sk, PartFeatureOperationEnum.kNewBodyOperation, 3)
	Dim sh As PlanarSketch = cd.Sketches.Add(PlaneS(cd, 1, s))
	sh.SketchCircles.AddByCenterRadius(VS(sh, 1, s, xh, no), 0.105)
	Ext(cd, sh, PartFeatureOperationEnum.kCutOperation, 10)
	SavePart(doc, name, True)
End Sub

Sub MakeSpar(side As Integer, name As String)
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneS(cd, side, 328))
	sk.SketchCircles.AddByCenterRadius(VS(sk, side, 328, XQ, 0), 0.8)
	sk.SketchCircles.AddByCenterRadius(VS(sk, side, 328, XQ, 0), 0.7)
	Ext(cd, sk, PartFeatureOperationEnum.kNewBodyOperation, 624)
	SavePart(doc, name, False)
End Sub

' ---------- узел V-оперения (копия vtol_rev6_parts2.vb MakeVNode; ред. 7.3: штифт и провод — в осях панели с установкой INC) ----------
Sub MakeVNode()
	Dim XPN As Double, NPN As Double, XWR As Double, NWR As Double
	RotXN(XPIN, 0, XPN, NPN)          ' штифт Ø6: x 1495,9, n +5,0
	RotXN(1415, 5, XWR, NWR)          ' канал провода серво: x 1414,8, n 7,2
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Cyl(cd, "X", 1420, 0, ZB, 37, 0, 200, PartFeatureOperationEnum.kNewBodyOperation)
	For Each ang As Double In New Double() {44, 136}   ' ред. 6.4: V 44°, лонжерон Ø16×1
		CylYZ(cd, 1352.5, 0, ZB, ang, 0, 48, 16, PartFeatureOperationEnum.kJoinOperation)   ' ред. 7.4: бобышка Ø32 (была Ø24 — запас 0,8)
		Dim sg As Double = If(ang < 90, 1, -1)
		CylYZ(cd, XPN, -sg * NPN * Math.Sin(44 * Math.PI / 180), ZB + NPN * Math.Cos(44 * Math.PI / 180), ang, 0, 36, 7, PartFeatureOperationEnum.kJoinOperation)
	Next
	Cyl(cd, "X", 1420, 0, ZB, 25.2, 0, 200.02, PartFeatureOperationEnum.kCutOperation)
	For Each ang As Double In New Double() {44, 136}
		CylYZ(cd, 1352.5, 0, ZB, ang, 16, 49, 8.05, PartFeatureOperationEnum.kCutOperation)
		Dim sg As Double = If(ang < 90, 1, -1)
		CylYZ(cd, XPN, -sg * NPN * Math.Sin(44 * Math.PI / 180), ZB + NPN * Math.Cos(44 * Math.PI / 180), ang, 15, 37, 3.05, PartFeatureOperationEnum.kCutOperation)
	Next
	' ред. 6.3: ложемент заднего серво наклона DS3235SG под узлом: корпус x 1430…1470, z ZB−39,5…ZB−19,5, вал −y (x 1460, z ZB−29,5)
	Box(cd, 1422, 1429.6, -7.25, 14, ZB - 39.5, ZB - 10, PartFeatureOperationEnum.kJoinOperation)
	Box(cd, 1470.4, 1478, -7.25, 14, ZB - 39.5, ZB - 10, PartFeatureOperationEnum.kJoinOperation)
	Box(cd, 1422, 1478, 9, 14, ZB - 19, ZB - 10, PartFeatureOperationEnum.kJoinOperation)
	Cyl(cd, "X", 1420, 0, ZB, 25.2, 0, 200.02, PartFeatureOperationEnum.kCutOperation)
	For Each xx As Double In New Double() {1425.25, 1474.75}
		For Each dz As Double In New Double() {-34.5, -24.5}
			Cyl(cd, "Y", xx, -2.25, ZB + dz, 2.5, 0, 10, PartFeatureOperationEnum.kCutOperation)
		Next
	Next
	For Each xx As Double In New Double() {1340, 1380}
		Cyl(cd, "Z", xx, 0, ZB - 15, 3.2, 0, 14, PartFeatureOperationEnum.kCutOperation)
	Next
	' провода серво V: Ø7 от оси балки вдоль панели (канал панели x 1415, n 5); в балке сверлить Ø7 по месту
	CylYZ(cd, XWR, -NWR * Math.Sin(44 * Math.PI / 180), ZB + NWR * Math.Cos(44 * Math.PI / 180), 44, 0, 22, 3.5, PartFeatureOperationEnum.kCutOperation)
	CylYZ(cd, XWR, NWR * Math.Sin(44 * Math.PI / 180), ZB + NWR * Math.Cos(44 * Math.PI / 180), 136, 0, 22, 3.5, PartFeatureOperationEnum.kCutOperation)
	Cyl(cd, "Z", 1490, 0, ZB - 15, 7, 0, 14, PartFeatureOperationEnum.kCutOperation)     ' провод серво наклона в балку (сверлить балку Ø7)
	SavePart(doc, "Uzel_V_operenia_ASA", True)
End Sub
Function PolyL(sk As PlanarSketch, xs() As Double, ys() As Double, zs() As Double) As System.Collections.Generic.List(Of SketchLine)
	Dim L As New System.Collections.Generic.List(Of SketchLine)
	Dim n As Integer = xs.Length
	For i As Integer = 0 To n - 1
		Dim j As Integer = (i + 1) Mod n
		Dim ln As SketchLine
		If i = 0 Then
			ln = sk.SketchLines.AddByTwoPoints(P2(sk, xs(i), ys(i), zs(i)), P2(sk, xs(j), ys(j), zs(j)))
		ElseIf j = 0 Then
			ln = sk.SketchLines.AddByTwoPoints(L(i - 1).EndSketchPoint, L(0).StartSketchPoint)
		Else
			ln = sk.SketchLines.AddByTwoPoints(L(i - 1).EndSketchPoint, P2(sk, xs(j), ys(j), zs(j)))
		End If
		L.Add(ln)
	Next
	Return L
End Function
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
Sub CylYZ(cd As PartComponentDefinition, x As Double, y0 As Double, z0 As Double, ang As Double, s0 As Double, s1 As Double, r As Double, op As PartFeatureOperationEnum)
	Dim a As Double = ang * Math.PI / 180
	Dim dy As Double = Math.Cos(a), dz As Double = Math.Sin(a)
	Dim ny As Double = -dz, nz As Double = dy
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneX(cd, x))
	Dim xs() As Double = {x, x, x, x}
	Dim ys() As Double = {y0 + s0 * dy, y0 + s1 * dy, y0 + s1 * dy + r * ny, y0 + s0 * dy + r * ny}
	Dim zs() As Double = {z0 + s0 * dz, z0 + s1 * dz, z0 + s1 * dz + r * nz, z0 + s0 * dz + r * nz}
	Dim L As System.Collections.Generic.List(Of SketchLine) = PolyL(sk, xs, ys, zs)
	cd.Features.RevolveFeatures.AddFull(sk.Profiles.AddForSolid(), L(0), op)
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
Private vNames() As String = {"V_lev_", "V_prav_", "Lonzheron_V_", "Ramka_servo_V_", "Kryshka_servo_V_", "Kabanchik_V_ASA", "Uzel_V_operenia"}
Sub DelV(asm As AssemblyDocument)
	Dim del As New System.Collections.Generic.List(Of ComponentOccurrence)
	For i As Integer = 1 To asm.ComponentDefinition.Occurrences.Count
		Try
			Dim o As ComponentOccurrence = asm.ComponentDefinition.Occurrences.Item(i)
			For Each s As String In vNames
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
' повторный запуск: убрать V-детали из открытой сборки и закрыть их документы, чтобы пересоздать файлы
Sub ClearAsm()
	Dim asm As AssemblyDocument = GetAsm(False)
	If asm Is Nothing Then Return
	DelV(asm)
	asm.Update()
	asm.Save()
	Dim toClose As New System.Collections.Generic.List(Of Document)
	For Each d As Document In ThisApplication.Documents
		Try
			Dim fn As String = System.IO.Path.GetFileName(d.FullFileName)
			If d.Views.Count = 0 AndAlso System.IO.Path.GetDirectoryName(d.FullFileName).Equals(folder, StringComparison.OrdinalIgnoreCase) Then
				For Each s As String In vNames
					If fn.StartsWith(s) Then toClose.Add(d) : Exit For
				Next
			End If
		Catch
		End Try
	Next
	For Each d As Document In toClose
		Try
			d.Close(True)
		Catch
		End Try
	Next
	sb.AppendLine("Закрыто документов V: " & toClose.Count)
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
