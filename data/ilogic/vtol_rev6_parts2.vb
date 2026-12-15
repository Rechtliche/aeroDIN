' VTOL tilt-tri, ред. 7.5 (14.11.2026: паз проводов в заднем узле наклона; ред. 7.4, 13.11.2026: ребро киля кронштейна наклона; окно регулятора в Г2 и полка выше; узел V — в правиле tail; повторный запуск безопасен) — остальные печатные детали: мотогондолы, узлы, нервюры, зализы,
' ложементы АКБ, плита авионики, хвостовые узлы, рамки люков, опоры. Каждая — .ipt + STL (мм).
' Система координат ЛА: x — от носка назад, y — вправо, z — вверх, z = 0 — днище гондолы.
Class ThisRule
Private sb As New System.Text.StringBuilder
Private folder As String
Private stlFolder As String
Private files As New System.Collections.Generic.List(Of String)
Private skinT() As Double = {2.0, 2.0, 2.0, 2.0, 2.0}   ' ред. 6.4: стенки гондолы 2,0 мм (было 1,0…1,5)
Private Const ZN As Double = 171.5      ' ось мотогондолы
Private Const YN As Double = 750.0      ' правая мотогондола
Private Const ZT As Double = 154.5      ' ось трубы гондолы Ø20
Private Const ZB As Double = 160.0      ' ось хвостовой балки

Sub Main()
	folder = System.IO.Path.Combine(System.Environment.GetFolderPath(System.Environment.SpecialFolder.DesktopDirectory), "VTOL", "1_Model")
	stlFolder = System.IO.Path.Combine(folder, "STL")
	System.IO.Directory.CreateDirectory(stlFolder)
	ClearMine()   ' ред. 7.4: повторный запуск безопасен — старые вхождения своих деталей удаляются до пересборки
	Safe("G1", Sub() MakeNacelle(1))
	Safe("G2", Sub() MakeNacelle(2))
	Safe("G3", Sub() MakeNacelle(3))
	Safe("Kolco G", Sub() MakeNacRing())
	Safe("Kronshtein", Sub() MakeTiltBracket())
	Safe("Vilka F", Sub() MakeFork())                 ' ред. 7: прямой привод переднего наклона
	Safe("Vtulka osi A", Sub() MakeAxleSleeve(1, "Vtulka_osi_naklona_ASA", True))
	Safe("Vtulka osi B", Sub() MakeAxleSleeve(-1, "Vtulka_osi_naklona_B", False))
	Safe("Mufta servo", Sub() MakeCoupling())
	Safe("Plecho R", Sub() MakeTiltArm(False))
	Safe("Rychag R", Sub() MakeRearLever())
	Safe("Nervyura750", Sub() MakeRib750())
	Safe("Kornevaya", Sub() MakeRootRib())
	Safe("Zaliz R", Sub() MakeFairing(1))
	Safe("Zaliz L", Sub() MakeFairing(-1))
'Safe("Homut stoyki", Sub() MakeGearClamp())   ' ред. 7.1: заменено убираемым шасси (vtol_rev7_shassi.vb)
'Safe("Pyatka perednyaya", Sub() MakeFoot("Pyatka_stoyki_D14_ASA", 600, YN, 14.1))   ' ред. 7.1: заменено убираемым шасси (vtol_rev7_shassi.vb)
'Safe("Pyatka zadnyaya", Sub() MakeFoot("Pyatka_lyzhi_D12_ASA", 1293, 0, 12.1))   ' ред. 7.1: заменено убираемым шасси (vtol_rev7_shassi.vb)
	Safe("Uzel zadniy", Sub() MakeRearNode())
'Safe("Homut lyzhi", Sub() MakeSkidClamp())   ' ред. 7.1: заменено убираемым шасси (vtol_rev7_shassi.vb)
	' ред. 6.4: обтекатели стоек шасси (каплевидные, t/c 0,4) — сопротивление шасси в ~10 раз меньше
'Safe("Obtekatel stoyki 1", Sub() MakeStrutFairing("Obtekatel_stoyki_niz_ASA", 600, YN, 14.4, -124, 2))   ' ред. 7.1: заменено убираемым шасси (vtol_rev7_shassi.vb)
'Safe("Obtekatel stoyki 2", Sub() MakeStrutFairing("Obtekatel_stoyki_verh_ASA", 600, YN, 14.4, 2, 128))   ' ред. 7.1: заменено убираемым шасси (vtol_rev7_shassi.vb)
'Safe("Obtekatel lyzhi 1", Sub() MakeStrutFairing("Obtekatel_lyzhi_niz_ASA", 1293, 0, 12.4, -124, -1))   ' ред. 7.1: заменено убираемым шасси (vtol_rev7_shassi.vb)
'Safe("Obtekatel lyzhi 2", Sub() MakeStrutFairing("Obtekatel_lyzhi_verh_ASA", 1293, 0, 12.4, -1, 120))   ' ред. 7.1: заменено убираемым шасси (vtol_rev7_shassi.vb)
'	Safe("Uzel V", Sub() MakeVNode())   ' ред. 7.4: узел V строит только vtol_rev6_tail.vb (иначе затирается)
	Safe("Lozhement F", Sub() MakeCradleF())
	Safe("Opora napravl", Sub() MakeRailSupport())
	Safe("Podves AKB R", Sub() MakeCradleR())
	Safe("Plita avioniki", Sub() MakeAvionics())
	Safe("GPS osnovanie", Sub() MakeGpsBase())
	Safe("GPS derzhatel", Sub() MakeGpsTop())
	Safe("Vtulka", Sub() MakeBushing())
	Safe("Ramka L0", Sub() MakeLip(2, "Ramka_lyuka_L0_ASA", 221, 449, 2.0))
	Safe("Ramka L1", Sub() MakeLip(3, "Ramka_lyuka_L1_ASA", 451, 679, 2.0))
	Safe("Ramka L2", Sub() MakeLip(4, "Ramka_lyuka_L2_ASA", 681, 929, 2.0))
	Safe("Ramka L3", Sub() MakeLip(5, "Ramka_lyuka_L3_ASA", 931, 1144, 2.0))
	Safe("Lozhement ESC F", Sub() MakeEscTrayF())     ' ред. 6.5
	Safe("Lozhement ESC R", Sub() MakeEscTrayR())     ' ред. 6.5
	Safe("Polka pitaniya", Sub() MakePowerShelf())    ' ред. 7: модуль питания + 2 BEC в S3
	' покупные / карбон — только для сборки
	Dim tubes(,) As Object = { _
		{"Truba_gondoly_D20x1.5_L330_prav", "X", 615.0, YN, ZT, 20.0, 1.5, 330.0}, _
		{"Truba_gondoly_D20x1.5_L330_lev", "X", 615.0, -YN, ZT, 20.0, 1.5, 330.0}, _
		{"Napravl_AKB_D6_L346_prav", "X", 513.0, 45.0, 8.0, 6.0, 0.0, 346.0}, _
		{"Napravl_AKB_D6_L346_lev", "X", 513.0, -45.0, 8.0, 6.0, 0.0, 346.0}, _
		{"Machta_GPS_D8_L150", "Z", 1072.0, 0.0, 248.0, 8.0, 1.0, 150.0}}   ' ред. 7: мачта 150 (было 90) — дальше от АКБ и силовых проводов
	For k As Integer = 0 To tubes.GetLength(0) - 1
		Dim kk As Integer = k
		Safe(CStr(tubes(k, 0)), Sub() MakeTube2(CStr(tubes(kk, 0)), CStr(tubes(kk, 1)), CDbl(tubes(kk, 2)), CDbl(tubes(kk, 3)), CDbl(tubes(kk, 4)), CDbl(tubes(kk, 5)), CDbl(tubes(kk, 6)), CDbl(tubes(kk, 7))))
	Next
	' сборка: добавить новые детали в VTOL_rev6_sborka.iam (левые копии симметричных деталей — со сдвигом по y)
	Try
		Dim ap As String = System.IO.Path.Combine(folder, "VTOL_rev6_sborka.iam")
		Dim asm As AssemblyDocument = ThisApplication.Documents.Open(ap, True)
		Dim tg As TransientGeometry = ThisApplication.TransientGeometry
		For Each f As String In files
			Dim m As Matrix = tg.CreateMatrix()
			Dim occ As ComponentOccurrence = asm.ComponentDefinition.Occurrences.Add(f, m)
			occ.Grounded = True
			Dim nm As String = System.IO.Path.GetFileNameWithoutExtension(f)
			If nm.StartsWith("G1_") Or nm.StartsWith("G2_") Or nm.StartsWith("G3_") Or nm.StartsWith("Kolco_") Or nm.StartsWith("Kronshtein_") Or nm.StartsWith("Vilka_naklona") Or nm.StartsWith("Vtulka_osi_naklona") Or nm.StartsWith("Mufta_servo") Or nm.StartsWith("Nervyura_y750") Or nm.StartsWith("Homut_stoyki") Or nm.StartsWith("Pyatka_stoyki") Or nm.StartsWith("Obtekatel_stoyki") Or nm.StartsWith("Lozhement_ESC_gondoly") Then
				Dim m2 As Matrix = tg.CreateMatrix()
				m2.SetTranslation(tg.CreateVector(0, -2 * YN / 10, 0))
				Dim o2 As ComponentOccurrence = asm.ComponentDefinition.Occurrences.Add(f, m2)
				o2.Grounded = True
			End If
			If nm.StartsWith("Kornevaya") Then
				Dim m3 As Matrix = tg.CreateMatrix()
				m3.SetTranslation(tg.CreateVector(0, -183 / 10, 0))
				Dim o3 As ComponentOccurrence = asm.ComponentDefinition.Occurrences.Add(f, m3)
				o3.Grounded = True
			End If
		Next
		asm.Save()
		ThisApplication.ActiveView.Fit()
		sb.AppendLine("Сборка дополнена: OK")
	Catch ex As Exception
		sb.AppendLine("Сборка: ОШИБКА " & ex.Message)
	End Try
	sb.AppendLine("После отдельного запуска: vtol_rev7_shassi.vb (прорези шасси в Г2 и шасси в сборке).")
	MessageBox.Show(sb.ToString(), "VTOL ред. 7.4 — детали 2")
End Sub
' ред. 7.4: удалить из сборки вхождения деталей этого правила (иначе повторный запуск даёт дубли, а занятые файлы не пересохраняются)
Sub ClearMine()
	Try
		Dim ap As String = System.IO.Path.Combine(folder, "VTOL_rev6_sborka.iam")
		If Not System.IO.File.Exists(ap) Then Exit Sub
		Dim asm As AssemblyDocument = ThisApplication.Documents.Open(ap, True)
		Dim pre() As String = {"G1_gondola", "G2_gondola", "G3_gondola", "Kolco_styka", "Kronshtein_naklona", "Vilka_naklona", "Vtulka_osi_naklona", "Mufta_servo_naklona", "Plecho_naklona", "Rychag_naklona", "Nervyura_y750", "Kornevaya_nervyura", "Zaliz_kryla", "Uzel_naklona_zadniy", "Lozhement_AKB", "Opora_napravl", "Podves_AKB", "Plita_avioniki", "Osnovanie_machty", "Derzhatel_GPS", "Vtulka_D25_D20", "Ramka_lyuka", "Lozhement_ESC", "Polka_pitaniya", "Truba_gondoly", "Napravl_AKB", "Machta_GPS"}
		Dim del As New System.Collections.Generic.List(Of ComponentOccurrence)
		For Each o As ComponentOccurrence In asm.ComponentDefinition.Occurrences
			For Each p As String In pre
				If o.Name.StartsWith(p) Then del.Add(o) : Exit For
			Next
		Next
		For Each o As ComponentOccurrence In del
			Try
				o.Delete()
			Catch
			End Try
		Next
		If del.Count > 0 Then asm.Save()
		ThisApplication.Documents.CloseAll(True)
		sb.AppendLine("Старых вхождений удалено: " & del.Count)
	Catch ex As Exception
		sb.AppendLine("Очистка сборки: " & ex.Message)
	End Try
End Sub

Function MakeTube2(name As String, axis As String, cx As Double, cy As Double, cz As Double, D As Double, wall As Double, L As Double) As String
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim sk As PlanarSketch
	If axis = "X" Then
		sk = cd.Sketches.Add(PlaneX(cd, cx))
	ElseIf axis = "Y" Then
		sk = cd.Sketches.Add(PlaneY(cd, cy))
	Else
		sk = cd.Sketches.Add(PlaneZ(cd, cz))
	End If
	sk.SketchCircles.AddByCenterRadius(P2(sk, cx, cy, cz), D / 20)
	If wall > 0 Then sk.SketchCircles.AddByCenterRadius(P2(sk, cx, cy, cz), (D - 2 * wall) / 20)
	Ext(cd, sk, PartFeatureOperationEnum.kNewBodyOperation, L)
	Return SavePart(doc, name, False)
End Function

' многоугольник, возвращает линии (для оси вращения)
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
' цилиндр (полный или кольцо) вдоль оси X / Y / Z, op — объединение/вырез/пересечение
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
' прямоугольный брус x0..x1, y0..y1, z0..z1
Sub Box(cd As PartComponentDefinition, x0 As Double, x1 As Double, y0 As Double, y1 As Double, z0 As Double, z1 As Double, op As PartFeatureOperationEnum)
	Dim zc As Double = (z0 + z1) / 2
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneZ(cd, zc))
	sk.SketchLines.AddAsTwoPointRectangle(P2(sk, x0, y0, zc), P2(sk, x1, y1, zc))
	Ext(cd, sk, op, z1 - z0)
End Sub
' цилиндр по произвольному направлению в плоскости YZ (на станции x): ось из (y0,z0) под углом ang к оси y, от s0 до s1, радиус r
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

' ---------- мотогондола: тело вращения; ред. 7: носовая часть Г1 Ø70 до x 470 (серво наклона соосно оси, мотор Ø68,7), переход на Ø60 к x 545 ----------
' части Г1 315…560, Г2 560…800, Г3 800…1034 (правая; левая — такая же)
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
Sub WingCut(cd As PartComponentDefinition, y0 As Double, y1 As Double)
	Dim oc As ObjectCollection = ThisApplication.TransientObjects.CreateObjectCollection()
	oc.Add(WingProfile(cd, y0, 1))
	oc.Add(WingProfile(cd, y1, 1))
	Dim ld As LoftDefinition = cd.Features.LoftFeatures.CreateLoftDefinition(oc, PartFeatureOperationEnum.kCutOperation)
	cd.Features.LoftFeatures.Add(ld)
End Sub
Sub MakeNacelle(part As Integer)
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	NacBody(cd, 0, PartFeatureOperationEnum.kNewBodyOperation)
	Dim xa() As Double = {0, 320, 560, 800}
	Dim xb() As Double = {0, 560, 800, 1034}
	Dim x0 As Double = xa(part), x1 As Double = xb(part)
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneY(cd, YN))
	If part > 1 Then sk.SketchLines.AddAsTwoPointRectangle(P2(sk, 250, YN, ZN - 60), P2(sk, x0, YN, ZN + 60))
	If part < 3 Then sk.SketchLines.AddAsTwoPointRectangle(P2(sk, x1, YN, ZN - 60), P2(sk, 1100, YN, ZN + 60))
	Ext(cd, sk, PartFeatureOperationEnum.kCutOperation, 100)
	Dim fc As FaceCollection = ThisApplication.TransientObjects.CreateFaceCollection()
	For Each f As Face In cd.SurfaceBodies.Item(1).Faces
		If f.SurfaceType = SurfaceTypeEnum.kPlaneSurface Then
			Dim pl As Plane = f.Geometry
			If Math.Abs(pl.Normal.X) > 0.99 Then
				Dim fxm As Double = f.PointOnFace.X * 10
				If (part > 1 AndAlso Math.Abs(fxm - x0) < 0.5) OrElse (part < 3 AndAlso Math.Abs(fxm - x1) < 0.5) Then fc.Add(f)
			End If
		End If
	Next
	cd.Features.ShellFeatures.Add(cd.Features.ShellFeatures.CreateShellDefinition(fc, 0.16, ShellDirectionEnum.kInsideShellDirection))   ' ред. 6.4: 1,6 мм
	If part = 1 Then
		' ред. 7: прорезь под плечо убрана; отверстия Ø25,4 под втулки оси наклона с обеих сторон (ось x 350, z ZN),
		' отверстие Ø3,4 снизу под винт M3 крепления кронштейна (x 400)
		Cyl(cd, "Y", 350, YN, ZN, 25.4, 0, 90, PartFeatureOperationEnum.kCutOperation)
		Cyl(cd, "Z", 400, YN, ZN - 34, 3.4, 0, 8, PartFeatureOperationEnum.kCutOperation)
	End If
	If part = 2 Then
		Cyl(cd, "Z", 600, YN, ZN - 30, 20.4, 0, 20, PartFeatureOperationEnum.kCutOperation)   ' проход стакана стойки
		Box(cd, 598, 628, YN + 16, YN + 30, 135, 170, PartFeatureOperationEnum.kCutOperation)   ' ред. 7.1: прорезь тяги уборки шасси
		' ред. 6.3: вентиляция регулятора (регулятор x 618…704 над трубой): 3 × Ø8 с каждого борта
		For Each xx As Double In New Double() {630, 660, 690}
			Cyl(cd, "Y", xx, YN, ZN + 6, 8, 0, 80, PartFeatureOperationEnum.kCutOperation)
		Next
		' ред. 7.4: окно над регулятором 85 × 36 — корпус H80A заподлицо в струе винта (в закрытой гондоле перегрев до 104…130 °C)
		Box(cd, 619.5, 704.5, YN - 18, YN + 18, ZN + 10, ZN + 35, PartFeatureOperationEnum.kCutOperation)
	End If
	If part = 3 Then
		Cyl(cd, "X", 1030, YN, ZN, 10, 0, 20, PartFeatureOperationEnum.kCutOperation)   ' ред. 6.3: выход воздуха в хвосте
	End If
	If part >= 2 Then WingCut(cd, YN - 40, YN + 40)
	Dim nm() As String = {"", "G1_gondola_nos_LW-ASA", "G2_gondola_sred_LW-ASA", "G3_gondola_hvost_LW-ASA"}
	SavePart(doc, nm(part), True)
End Sub
' кольцо стыка Г1/Г2 на x = 560 (вклеивается в обе части)
Sub MakeNacRing()
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Cyl(cd, "X", 560, YN, ZN, 56.7, 50.7, 16, PartFeatureOperationEnum.kNewBodyOperation)
	Cyl(cd, "X", 560, YN, ZT, 20.6, 0, 30, PartFeatureOperationEnum.kCutOperation)
	SavePart(doc, "Kolco_styka_G1G2_ASA", True)
End Sub

' ---------- ред. 7: кронштейн переднего наклона (внутри Г1 Ø70) — серво KST X20-8.4-50 соосно оси наклона ----------
' серво лежит: корпус x 339,75…380,25 (вал в 10,25 мм от переднего торца), z ZN±10,5, y YN−19…+19, вал +y на оси (x 350, z ZN)
' уши на y YN+7,5 (стойки x 332…339,4 и 380,6…388, винты M3 49,5 × 10); щёки-гнёзда втулок оси Ø25,2: A y +20…+31, B y −31…−24
' киль на трубе Ø20 (седло x 445…500), лапка с винтом M3 через обшивку снизу (x 400)
Sub MakeTiltBracket()
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim jn As PartFeatureOperationEnum = PartFeatureOperationEnum.kJoinOperation
	Dim ct As PartFeatureOperationEnum = PartFeatureOperationEnum.kCutOperation
	Box(cd, 445, 500, YN - 21, YN + 21, ZN - 30, ZN - 2, PartFeatureOperationEnum.kNewBodyOperation)        ' седло на трубе
	Cyl(cd, "X", 460, YN, ZN, 70, 44, 10, jn)                                                                ' полукольца под вклейку в обшивку
	Cyl(cd, "X", 495, YN, ZN, 70, 44, 10, jn)
	Box(cd, 450, 505, YN - 40, YN + 40, ZN - 2, ZN + 40, ct)
	Box(cd, 388, 500, YN - 4, YN + 4, ZN - 20, ZN + 10.5, jn)                                               ' ред. 7.4: ребро киля 8 мм (13 кгс: 62 → 5 МПа)
	Box(cd, 332, 448, YN - 12, YN + 12, ZN - 27, ZN - 20, jn)                                                ' киль
	Box(cd, 332, 368, YN - 31, YN + 31, ZN - 27, ZN - 20, jn)                                                ' плита щёк
	Box(cd, 332, 388, YN - 14, YN + 7.5, ZN - 20, ZN - 10.5, jn)                                            ' ложе под серво
	Box(cd, 332, 339.4, YN - 14, YN + 7.5, ZN - 10.5, ZN + 10.5, jn)                                        ' стойки ушей
	Box(cd, 380.6, 388, YN - 14, YN + 7.5, ZN - 10.5, ZN + 10.5, jn)
	Cyl(cd, "Y", 350, YN + 25.5, ZN, 36, 0, 11, jn)                                                           ' щека A (сторона вала)
	Box(cd, 332, 368, YN + 20, YN + 31, ZN - 27, ZN, jn)
	Cyl(cd, "Y", 350, YN - 27.5, ZN, 36, 0, 7, jn)                                                            ' щека B (провода мотора)
	Box(cd, 332, 368, YN - 31, YN - 24, ZN - 27, ZN, jn)
	Box(cd, 395, 405, YN - 8, YN + 8, ZN - 36, ZN - 20, jn)                                                  ' лапка к обшивке
	NacBody(cd, 2.0, PartFeatureOperationEnum.kIntersectOperation)                                         ' вписать в Г1 (внутр. R 33,4, зазор 0,4)
	Cyl(cd, "Y", 350, YN + 25.5, ZN, 25.2, 0, 13, ct)                                                         ' гнёзда втулок Ø25,2
	Cyl(cd, "Y", 350, YN - 27.5, ZN, 25.2, 0, 9, ct)
	Box(cd, 350, 372, YN + 19, YN + 32, ZN - 6, ZN + 6, ct)                                                   ' паз под вал серво (серво заводится сзади)
	Box(cd, 342, 358, YN - 31, YN - 23, ZN - 27, ZN - 8, ct)                                                  ' проход проводов мотора вниз из втулки B
	For Each xx As Double In New Double() {335.25, 384.75}                                                   ' уши: Ø2,5 под саморезы/винты M3
		For Each dz As Double In New Double() {-5, 5}
			Cyl(cd, "Y", xx, YN + 2.5, ZN + dz, 2.5, 0, 10, ct)
		Next
	Next
	Cyl(cd, "X", 500, YN, ZT, 20.2, 0, 120, ct)                                                               ' труба Ø20
	For Each xx As Double In New Double() {462, 488}
		Cyl(cd, "Y", xx, YN, ZT, 3.2, 0, 60, ct)
	Next
	Cyl(cd, "Z", 400, YN, ZN - 30, 2.5, 0, 12, ct)                                                            ' M3 через обшивку снизу
	SavePart(doc, "Kronshtein_naklona_ASA", True)
End Sub

' ---------- ред. 7: вилка переднего наклона (прямой привод): ступицы на подшипниках 6805-2RS (25×37×7) снаружи Г1, площадка мотора V6215 ----------
' «крейсер»: площадка x 274…282 (R 68…76 от оси), пластины A (+y, сторона серво) y YN+37…+49, B y YN−49…−37 (зазор до обшивки Г1 2 мм), балки 30 мм
' крепление мотора 4 × M4 на Ø25 (по диагоналям), центр Ø16; 4 термовставки M3 (Ø4,0) на R 19 со стороны A под муфту серво
Sub MakeFork()
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim jn As PartFeatureOperationEnum = PartFeatureOperationEnum.kJoinOperation
	Dim ct As PartFeatureOperationEnum = PartFeatureOperationEnum.kCutOperation
	Box(cd, 274, 282, YN - 49, YN + 49, ZN - 34, ZN + 34, PartFeatureOperationEnum.kNewBodyOperation)
	For Each sg As Integer In New Integer() {1, -1}
		Cyl(cd, "Y", 350, YN + sg * 43, ZN, 48, 0, 12, jn)
		Box(cd, 280, 350, Math.Min(YN + sg * 37, YN + sg * 49), Math.Max(YN + sg * 37, YN + sg * 49), ZN - 15, ZN + 15, jn)
	Next
	For Each sg As Integer In New Integer() {1, -1}
		Cyl(cd, "Y", 350, YN + sg * 40.5, ZN, 37.05, 0, 7, ct)     ' гнездо подшипника, y 37…44
		Cyl(cd, "Y", 350, YN + sg * 43, ZN, 31, 0, 14, ct)         ' окно Ø31 (буртик втулки, муфта / провода)
	Next
	For Each q As Double In New Double() {45, 135, 225, 315}
		Dim b As Double = q * Math.PI / 180
		Cyl(cd, "Y", 350 + 19 * Math.Cos(b), YN + 46.5, ZN + 19 * Math.Sin(b), 4.0, 0, 5, ct)
		Cyl(cd, "X", 278, YN + 12.5 * Math.Cos(b), ZN + 12.5 * Math.Sin(b), 4.3, 0, 12, ct)
	Next
	Cyl(cd, "X", 278, YN, ZN, 16, 0, 12, ct)
	For Each dy As Double In New Double() {-30, 30}
		Box(cd, 272, 284, YN + dy - 6, YN + dy + 6, ZN - 22, ZN + 22, ct)
	Next
	For Each xx As Double In New Double() {300, 325}
		Box(cd, xx - 1.75, xx + 1.75, YN - 50, YN - 36, ZN + 10, ZN + 11.8, ct)
	Next
	SavePart(doc, "Vilka_naklona_perednyaya_ASA", True)
End Sub
' ---------- ред. 7: втулка оси наклона (ASA 100 %): Ø25 (подшипник 6805), отв. Ø21,5, буртик Ø30 снаружи; y ±24…±44, буртик ±44…±46 ----------
Sub MakeAxleSleeve(sg As Integer, name As String, stl As Boolean)
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Cyl(cd, "Y", 350, YN + sg * 34, ZN, 25, 21.5, 20, PartFeatureOperationEnum.kNewBodyOperation)
	Cyl(cd, "Y", 350, YN + sg * 45, ZN, 30, 21.5, 2, PartFeatureOperationEnum.kJoinOperation)
	SavePart(doc, name, stl)
End Sub
' ---------- ред. 7: муфта серво (ASA 100 %): крышка Ø44 (y 49…53) на 4 винта M3 в пластину A, ступица Ø20 (y 24…49) до диска качалки ----------
' пазы ±8° на R 19 — точная выставка «крейсер = 0°» (шлиц 25T даёт шаг 14,4°); 4 × Ø3,2 на Ø14 сквозь — винты M3×30 в диск качалки 25T
Sub MakeCoupling()
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Cyl(cd, "Y", 350, YN + 51, ZN, 44, 0, 4, PartFeatureOperationEnum.kNewBodyOperation)
	Cyl(cd, "Y", 350, YN + 36.5, ZN, 20, 0, 25, PartFeatureOperationEnum.kJoinOperation)
	For Each q As Double In New Double() {45, 135, 225, 315}
		For k As Integer = -4 To 4
			Dim b As Double = (q + 2 * k) * Math.PI / 180
			Cyl(cd, "Y", 350 + 19 * Math.Cos(b), YN + 51, ZN + 19 * Math.Sin(b), 3.2, 0, 6, PartFeatureOperationEnum.kCutOperation)
		Next
		Dim b2 As Double = (q + 45) * Math.PI / 180
		Cyl(cd, "Y", 350 + 7 * Math.Cos(b2), YN + 38.5, ZN + 7 * Math.Sin(b2), 3.2, 0, 30, PartFeatureOperationEnum.kCutOperation)
	Next
	SavePart(doc, "Mufta_servo_naklona_ASA", True)
End Sub

' ---------- плечо мотора (ASA 100 %): ступица на оси Ø8 (лыска + винт M3), балка 30 × 12, площадка мотора Ø50 ----------
' переднее: ось x 350, z ZN; в крейсере балка вперёд (−x), площадка x 276…282 (R 68…74 от оси), рычаг R13 под 55° за балкой (y YN+4,5…7,5)
' заднее: ось x 1700, z ZB; в крейсере балка назад (+x), площадка x 1722…1728 (R 22…28, ред. 7), рычаг — отдельная деталь снаружи левой щеки
Sub MakeTiltArm(front As Boolean)
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim xp As Double = If(front, 350, 1700), yc As Double = If(front, YN, 0), zc As Double = If(front, ZN, ZB)
	Dim sg As Double = If(front, -1, 1)
	Dim r0 As Double = If(front, 68, 22), r1 As Double = If(front, 74, 28)   ' ред. 7: заднее R 22…28 (было 15…21 — площадка в висении упиралась в хомут узла)
	If front Then
		Cyl(cd, "Y", xp, yc - 4.25, zc, 22, 0, 23.5, PartFeatureOperationEnum.kNewBodyOperation)   ' ступица y −16…+7,5: над осью проходит тяга
	Else
		Cyl(cd, "Y", xp, yc, zc, 22, 0, 32, PartFeatureOperationEnum.kNewBodyOperation)
	End If
	Box(cd, Math.Min(xp, xp + sg * r0), Math.Max(xp, xp + sg * r0), yc - 15, yc + 15, zc - 6, zc + 6, PartFeatureOperationEnum.kJoinOperation)
	Cyl(cd, "X", xp + sg * (r0 + r1) / 2, yc, zc, 50, 0, r1 - r0, PartFeatureOperationEnum.kJoinOperation)
	If front Then
		' рычаг под тягу: R13, 125° от +x в положении «крейсер», плоскость y YN+5…8
		Dim a As Double = 125 * Math.PI / 180
		Dim xe As Double = xp + 13 * Math.Cos(a), ze As Double = zc + 13 * Math.Sin(a)
		Dim sk As PlanarSketch = cd.Sketches.Add(PlaneY(cd, yc + 6))
		Dim xs() As Double = {xp - 5 * Math.Sin(a), xe - 4.5 * Math.Sin(a), xe + 4.5 * Math.Cos(a), xe + 4.5 * Math.Sin(a), xp + 5 * Math.Sin(a)}
		Dim zs() As Double = {zc + 5 * Math.Cos(a), ze + 4.5 * Math.Cos(a), ze + 4.5 * Math.Sin(a), ze - 4.5 * Math.Cos(a), zc - 5 * Math.Cos(a)}
		Dim ys() As Double = {yc + 6, yc + 6, yc + 6, yc + 6, yc + 6}
		Poly(sk, xs, ys, zs)
		Ext(cd, sk, PartFeatureOperationEnum.kJoinOperation, 3)
		Cyl(cd, "Y", xe, yc + 6, ze, 3.1, 0, 10, PartFeatureOperationEnum.kCutOperation)   ' M3 шаровой наконечник
	End If
	' ось Ø8 (Ø8,1), винт M3 на лыску, отверстие под вал мотора Ø12, пазы крепления мотора M3/M4 (R 11…22, через 90°, по диагоналям)
	Cyl(cd, "Y", xp, yc, zc, 8.1, 0, 40, PartFeatureOperationEnum.kCutOperation)
	Cyl(cd, "Z", xp, yc - 8, zc, 2.6, 0, 30, PartFeatureOperationEnum.kCutOperation)
	Cyl(cd, "X", xp + sg * (r0 + r1) / 2, yc, zc, If(front, 12, 14), 0, 20, PartFeatureOperationEnum.kCutOperation)   ' ред. 7: Ø14 под вал V6215
	Dim xm As Double = xp + sg * (r0 + r1) / 2
	For Each q As Double In New Double() {45, 135, 225, 315}
		Dim b As Double = q * Math.PI / 180
		Dim sk2 As PlanarSketch = cd.Sketches.Add(PlaneX(cd, xm))
		Dim ca As Double = Math.Cos(b), sa As Double = Math.Sin(b)
		Dim xs2() As Double = {xm, xm, xm, xm}
		Dim ys2() As Double = {yc + 11 * ca - 2.1 * sa, yc + 22 * ca - 2.1 * sa, yc + 22 * ca + 2.1 * sa, yc + 11 * ca + 2.1 * sa}
		Dim zs2() As Double = {zc + 11 * sa + 2.1 * ca, zc + 22 * sa + 2.1 * ca, zc + 22 * sa - 2.1 * ca, zc + 11 * sa - 2.1 * ca}
		Poly(sk2, xs2, ys2, zs2)
		Ext(cd, sk2, PartFeatureOperationEnum.kCutOperation, 20)
	Next
	SavePart(doc, If(front, "Plecho_naklona_perednee_ASA", "Plecho_naklona_zadnee_ASA"), True)
End Sub
' рычаг заднего наклона: на оси Ø8 снаружи левой щеки (y −23,5…−26,5), R20, −45° от +x в положении «крейсер»
Sub MakeRearLever()
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim a As Double = -45 * Math.PI / 180
	Dim xe As Double = 1700 + 20 * Math.Cos(a), ze As Double = ZB + 20 * Math.Sin(a)
	Cyl(cd, "Y", 1700, -25, ZB, 16, 0, 3, PartFeatureOperationEnum.kNewBodyOperation)
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneY(cd, -25))
	Dim xs() As Double = {1700 - 6 * Math.Sin(a), xe - 4.5 * Math.Sin(a), xe + 4.5 * Math.Cos(a), xe + 4.5 * Math.Sin(a), 1700 + 6 * Math.Sin(a)}
	Dim zs() As Double = {ZB + 6 * Math.Cos(a), ze + 4.5 * Math.Cos(a), ze + 4.5 * Math.Sin(a), ze - 4.5 * Math.Cos(a), ZB - 6 * Math.Cos(a)}
	Dim ys() As Double = {-25, -25, -25, -25, -25}
	Poly(sk, xs, ys, zs)
	Ext(cd, sk, PartFeatureOperationEnum.kJoinOperation, 3)
	Cyl(cd, "Y", 1700, -28.5, ZB, 12, 0, 4, PartFeatureOperationEnum.kJoinOperation)      ' ступица с винтом на лыску
	Cyl(cd, "Y", 1700, -26, ZB, 8.1, 0, 12, PartFeatureOperationEnum.kCutOperation)
	Cyl(cd, "Z", 1700, -28.5, ZB, 2.6, 0, 16, PartFeatureOperationEnum.kCutOperation)
	Cyl(cd, "Y", xe, -25, ze, 3.1, 0, 10, PartFeatureOperationEnum.kCutOperation)   ' M3 шаровой наконечник
	SavePart(doc, "Rychag_naklona_zadniy_ASA", True)
End Sub

' ---------- силовая нервюра y = 750 (ASA 100 %, 12 мм): гильза Ø27, стакан трубы гондолы Ø20 ----------
Sub MakeRib750()
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim pr As Profile = WingProfile(cd, YN, 1)
	Dim ed As ExtrudeDefinition = cd.Features.ExtrudeFeatures.CreateExtrudeDefinition(pr, PartFeatureOperationEnum.kNewBodyOperation)
	ed.SetDistanceExtent(1.2, PartFeatureExtentDirectionEnum.kSymmetricExtentDirection)
	cd.Features.ExtrudeFeatures.Add(ed)
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneY(cd, YN))
	sk.SketchLines.AddAsTwoPointRectangle(P2(sk, 840, YN, 100), P2(sk, 1100, YN, 250))
	Ext(cd, sk, PartFeatureOperationEnum.kCutOperation, 40)
	Cyl(cd, "X", 765, YN, ZT, 28, 0, 30, PartFeatureOperationEnum.kJoinOperation)
	Cyl(cd, "X", 780, YN, ZN, 56, 0, 140, PartFeatureOperationEnum.kIntersectOperation)   ' не выходить из мотогондолы
	Cyl(cd, "Y", 796, YN, 175, 34, 0, 40, PartFeatureOperationEnum.kJoinOperation)   ' ступица на гильзе, клей L 40
	Cyl(cd, "Y", 796, YN, 175, 27.1, 0, 50, PartFeatureOperationEnum.kCutOperation)
	Cyl(cd, "X", 740, YN, ZT, 20.2, 0, 80, PartFeatureOperationEnum.kCutOperation)
	Cyl(cd, "Y", 770, YN, ZT, 3.2, 0, 40, PartFeatureOperationEnum.kCutOperation)
	SavePart(doc, "Nervyura_y750_ASA", True)
End Sub
' ---------- корневая нервюра консоли y = 90 (3 мм): гильза Ø27, штифт Ø10 ----------
Sub MakeRootRib()
	For part As Integer = 0 To 1
		Dim doc As PartDocument = NewPart()
		Dim cd As PartComponentDefinition = doc.ComponentDefinition
		Dim pr As Profile = WingProfile(cd, 91.5, 1)
		Dim ed As ExtrudeDefinition = cd.Features.ExtrudeFeatures.CreateExtrudeDefinition(pr, PartFeatureOperationEnum.kNewBodyOperation)
		ed.SetDistanceExtent(0.3, PartFeatureExtentDirectionEnum.kSymmetricExtentDirection)
		cd.Features.ExtrudeFeatures.Add(ed)
		Cyl(cd, "Y", 796, 91.5, 175, 27.1, 0, 10, PartFeatureOperationEnum.kCutOperation)
		Cyl(cd, "Y", 915, 91.5, 182, 10.1, 0, 10, PartFeatureOperationEnum.kCutOperation)
		Cyl(cd, "Y", 738, 91.5, 170, 16.5, 0, 10, PartFeatureOperationEnum.kCutOperation)   ' ред. 6.3: силовой канал
		Cyl(cd, "Y", 941, 91.5, 172, 6.5, 0, 10, PartFeatureOperationEnum.kCutOperation)    ' ред. 6.3: провод серво элерона
		Dim sk As PlanarSketch = cd.Sketches.Add(PlaneY(cd, 91.5))
		If part = 0 Then
			sk.SketchLines.AddAsTwoPointRectangle(P2(sk, 860, 91.5, 100), P2(sk, 1200, 91.5, 250))
		Else
			sk.SketchLines.AddAsTwoPointRectangle(P2(sk, 600, 91.5, 100), P2(sk, 860, 91.5, 250))
		End If
		Ext(cd, sk, PartFeatureOperationEnum.kCutOperation, 10)
		SavePart(doc, If(part = 0, "Kornevaya_nervyura_y90_perednyaya_ASA", "Kornevaya_nervyura_y90_zadnyaya_ASA"), True)
	Next
End Sub

' ---------- зализ крыла BWB: от верхней кромки скоса гондолы (y 60, z 190) к верху профиля у корня (y 90), x 702…950 ----------
Function ZUp(x As Double) As Double
	Dim c As Double = 384 - 134 * 90 / 1500.0
	Dim xle As Double = 796 - 0.25 * c
	Dim xc As Double = Math.Min(1, Math.Max(0.003, (x - xle) / c))
	Dim yt As Double = 5 * 0.12 * (0.2969 * Math.Sqrt(xc) - 0.126 * xc - 0.3516 * xc ^ 2 + 0.2843 * xc ^ 3 - 0.1015 * xc ^ 4)
	Dim yc As Double = If(xc < 0.4, 0.04 / 0.16 * (0.8 * xc - xc ^ 2), 0.04 / 0.36 * (0.2 + 0.8 * xc - xc ^ 2))
	Dim inc As Double = 2 * Math.PI / 180
	Return Math.Max(163, 166.5 + c * (-xc * Math.Sin(inc) + (yc + yt) * Math.Cos(inc)))
End Function
Sub MakeFairing(side As Integer)
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim oc As ObjectCollection = ThisApplication.TransientObjects.CreateObjectCollection()
	Dim n As Integer = 12
	For k As Integer = 0 To n
		Dim x As Double = 703 + (950 - 703) * k / n
		Dim sk As PlanarSketch = cd.Sketches.Add(PlaneX(cd, x))
		Dim xs() As Double = {x, x, x}
		Dim ys() As Double = {side * 60, side * 90, side * 90}
		Dim zs() As Double = {190, 160, ZUp(x)}
		Poly(sk, xs, ys, zs)
		oc.Add(sk.Profiles.AddForSolid())
	Next
	cd.Features.LoftFeatures.Add(cd.Features.LoftFeatures.CreateLoftDefinition(oc, PartFeatureOperationEnum.kNewBodyOperation))
	Dim fc As FaceCollection = ThisApplication.TransientObjects.CreateFaceCollection()
	For Each f As Face In cd.SurfaceBodies.Item(1).Faces
		If f.SurfaceType = SurfaceTypeEnum.kPlaneSurface Then
			Dim pl As Plane = f.Geometry
			If Math.Abs(pl.Normal.X) < 0.2 Then fc.Add(f)
		End If
	Next
	cd.Features.ShellFeatures.Add(cd.Features.ShellFeatures.CreateShellDefinition(fc, 0.16, ShellDirectionEnum.kInsideShellDirection))
	SavePart(doc, If(side > 0, "Zaliz_kryla_prav_LW-ASA", "Zaliz_kryla_lev_LW-ASA"), True)
End Sub

' ---------- стакан передней стойки на трубе гондолы, x = 600 ----------
Sub MakeGearClamp()
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Cyl(cd, "X", 600, YN, ZT, 28, 0, 30, PartFeatureOperationEnum.kNewBodyOperation)
	Cyl(cd, "X", 600, YN, ZN, 56, 0, 40, PartFeatureOperationEnum.kIntersectOperation)
	Cyl(cd, "Z", 600, YN, 140, 20, 0, 20, PartFeatureOperationEnum.kJoinOperation)
	Cyl(cd, "X", 600, YN, ZT, 20.2, 0, 40, PartFeatureOperationEnum.kCutOperation)
	Cyl(cd, "Z", 600, YN, 137, 14.1, 0, 14, PartFeatureOperationEnum.kCutOperation)
	Cyl(cd, "Y", 600, YN, 136, 3.2, 0, 30, PartFeatureOperationEnum.kCutOperation)
	Cyl(cd, "Y", 600, YN, ZT + 6, 3.2, 0, 40, PartFeatureOperationEnum.kCutOperation)
	SavePart(doc, "Homut_stoyki_ASA", True)
End Sub
' ---------- ред. 6.4: обтекатель стойки — профиль NACA 00xx, t/c = (d + 4)/хорда, отверстие на 30 % хорды, задняя кромка срезана на 95 % ----------
Sub MakeStrutFairing(name As String, x As Double, y As Double, dBore As Double, z0 As Double, z1 As Double)
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim tmax As Double = dBore + 4, c As Double = tmax / 0.4, xle As Double = x - 0.3 * c
	Dim zc As Double = (z0 + z1) / 2
	Dim sk As PlanarSketch = cd.Sketches.Add(PlaneZ(cd, zc))
	Dim n As Integer = 14
	Dim xs(2 * n + 1) As Double, ys(2 * n + 1) As Double, zs(2 * n + 1) As Double
	For k As Integer = 0 To n
		Dim xc As Double = 0.95 * (1 - Math.Cos(Math.PI / 2 * k / n))
		Dim yt As Double = 5 * 0.4 * (0.2969 * Math.Sqrt(xc) - 0.126 * xc - 0.3516 * xc ^ 2 + 0.2843 * xc ^ 3 - 0.1015 * xc ^ 4) * c
		xs(k) = xle + xc * c : ys(k) = y + Math.Max(yt, 0.2) : zs(k) = zc
		xs(2 * n + 1 - k) = xle + xc * c : ys(2 * n + 1 - k) = y - Math.Max(yt, 0.2) : zs(2 * n + 1 - k) = zc
	Next
	Poly(sk, xs, ys, zs)
	Ext(cd, sk, PartFeatureOperationEnum.kNewBodyOperation, z1 - z0)
	Cyl(cd, "Z", x, y, zc, dBore, 0, z1 - z0 + 2, PartFeatureOperationEnum.kCutOperation)
	SavePart(doc, name, True)
End Sub

' ---------- пятка-опора на конец стойки / лыжи ----------
Sub MakeFoot(name As String, x As Double, y As Double, dBore As Double)
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Cyl(cd, "Z", x, y, -148, 44, 0, 4, PartFeatureOperationEnum.kNewBodyOperation)
	Cyl(cd, "Z", x, y, -137, dBore + 6, 0, 22, PartFeatureOperationEnum.kJoinOperation)
	Cyl(cd, "Z", x, y, -134, dBore, 0, 16, PartFeatureOperationEnum.kCutOperation)
	SavePart(doc, name, True)
End Sub

' ---------- задний узел наклона, ред. 6.3: хомут на конце балки 1600…1686 (ступица плеча Ø22 с R11 — зазор 3 мм), вилка с подшипниками на оси x = 1700 ----------
' щёки скруглены R14 вокруг оси (площадка мотора с R 15). Серво — под узлом V (x 1430…1470), тяга к рычагу снаружи левой щеки.
Sub MakeRearNode()
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Cyl(cd, "X", 1643, 0, ZB, 37, 0, 86, PartFeatureOperationEnum.kNewBodyOperation)
	Box(cd, 1680, 1700, 17, 21, ZB - 14, ZB + 14, PartFeatureOperationEnum.kJoinOperation)
	Box(cd, 1680, 1700, -21, -17, ZB - 14, ZB + 14, PartFeatureOperationEnum.kJoinOperation)
	Cyl(cd, "Y", 1700, 19, ZB, 28, 0, 4, PartFeatureOperationEnum.kJoinOperation)
	Cyl(cd, "Y", 1700, -19, ZB, 28, 0, 4, PartFeatureOperationEnum.kJoinOperation)
	Cyl(cd, "Y", 1700, 20, ZB, 24, 0, 6, PartFeatureOperationEnum.kJoinOperation)
	Cyl(cd, "Y", 1700, -20, ZB, 24, 0, 6, PartFeatureOperationEnum.kJoinOperation)
	Cyl(cd, "X", 1643, 0, ZB, 25.2, 0, 86.02, PartFeatureOperationEnum.kCutOperation)
	Cyl(cd, "Y", 1700, 0, ZB, 10, 0, 60, PartFeatureOperationEnum.kCutOperation)
	Cyl(cd, "Y", 1700, 20.5, ZB, 16, 0, 5, PartFeatureOperationEnum.kCutOperation)
	Cyl(cd, "Y", 1700, -20.5, ZB, 16, 0, 5, PartFeatureOperationEnum.kCutOperation)
	For Each xx As Double In New Double() {1625, 1655}
		Cyl(cd, "Z", xx, 0, ZB + 15, 3.2, 0, 14, PartFeatureOperationEnum.kCutOperation)
	Next
	' ред. 7.5: вывод фаз заднего мотора из балки — паз 9 × 18 вдоль x (1613…1631; было Ø7 на x 1612): 3 провода 14 AWG.
	'  В балке пропилить такой же паз снизу (надфилем по пазу узла).
	For Each xx As Double In New Double() {1617.5, 1626.5}
		Cyl(cd, "Z", xx, 0, ZB - 15, 9, 0, 14, PartFeatureOperationEnum.kCutOperation)
	Next
	Box(cd, 1617.5, 1626.5, -4.5, 4.5, ZB - 22, ZB - 8, PartFeatureOperationEnum.kCutOperation)
	SavePart(doc, "Uzel_naklona_zadniy_ASA", True)
End Sub
' ---------- хомут задней лыжи на балке, x 1270…1316 ----------
Sub MakeSkidClamp()
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Cyl(cd, "X", 1293, 0, ZB, 37, 0, 46, PartFeatureOperationEnum.kNewBodyOperation)
	Cyl(cd, "Z", 1293, 0, 137, 22, 0, 30, PartFeatureOperationEnum.kJoinOperation)
	Cyl(cd, "X", 1293, 0, ZB, 25.2, 0, 46.02, PartFeatureOperationEnum.kCutOperation)
	Cyl(cd, "Z", 1293, 0, 130, 12.1, 0, 30, PartFeatureOperationEnum.kCutOperation)
	Cyl(cd, "Y", 1293, 0, 130, 3.2, 0, 30, PartFeatureOperationEnum.kCutOperation)
	Cyl(cd, "Z", 1281, 0, ZB + 15, 3.2, 0, 14, PartFeatureOperationEnum.kCutOperation)
	SavePart(doc, "Homut_lyzhi_ASA", True)
End Sub
' ---------- узел V-оперения: хомут 1320…1520, гнёзда лонжеронов Ø16 (x 1352,5) и штифтов Ø6 (x 1496) под ±44° (ред. 6.4) ----------
Sub MakeVNode()
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Cyl(cd, "X", 1420, 0, ZB, 37, 0, 200, PartFeatureOperationEnum.kNewBodyOperation)
	For Each ang As Double In New Double() {44, 136}   ' ред. 6.4: V 44°, лонжерон Ø16×1
		CylYZ(cd, 1352.5, 0, ZB, ang, 0, 48, 16, PartFeatureOperationEnum.kJoinOperation)   ' ред. 7.4: Ø32
		Dim sg As Double = If(ang < 90, 1, -1)       ' ред. 7.3: штифт под установку панели −2°: x 1495,9, n +5,0 (было x 1496, n 0)
		CylYZ(cd, 1495.913, -sg * 5.008 * Math.Sin(44 * Math.PI / 180), ZB + 5.008 * Math.Cos(44 * Math.PI / 180), ang, 0, 36, 7, PartFeatureOperationEnum.kJoinOperation)
	Next
	Cyl(cd, "X", 1420, 0, ZB, 25.2, 0, 200.02, PartFeatureOperationEnum.kCutOperation)
	For Each ang As Double In New Double() {44, 136}
		CylYZ(cd, 1352.5, 0, ZB, ang, 16, 49, 8.05, PartFeatureOperationEnum.kCutOperation)
		Dim sg As Double = If(ang < 90, 1, -1)
		CylYZ(cd, 1495.913, -sg * 5.008 * Math.Sin(44 * Math.PI / 180), ZB + 5.008 * Math.Cos(44 * Math.PI / 180), ang, 15, 37, 3.05, PartFeatureOperationEnum.kCutOperation)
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
	CylYZ(cd, 1414.787, -7.178 * Math.Sin(44 * Math.PI / 180), ZB + 7.178 * Math.Cos(44 * Math.PI / 180), 44, 0, 22, 3.5, PartFeatureOperationEnum.kCutOperation)   ' ред. 7.3: x 1414,8, n 7,2
	CylYZ(cd, 1414.787, 7.178 * Math.Sin(44 * Math.PI / 180), ZB + 7.178 * Math.Cos(44 * Math.PI / 180), 136, 0, 22, 3.5, PartFeatureOperationEnum.kCutOperation)
	Cyl(cd, "Z", 1490, 0, ZB - 15, 7, 0, 14, PartFeatureOperationEnum.kCutOperation)     ' провод серво наклона в балку (сверлить балку Ø7)
	SavePart(doc, "Uzel_V_operenia_ASA", True)
End Sub

Function SecT(x As Double, th As Double) As Double
	Dim h As Double = 0.5
	Dim s1 As Double = Math.Abs(BotZ(x + h) - BotZ(x - h)) / (2 * h)
	Dim s2 As Double = Math.Abs(HalfW(x + h) - HalfW(x - h)) / (2 * h)
	Dim s3 As Double = Math.Abs(TopZ(x + h) - TopZ(x - h)) / (2 * h)
	Dim s As Double = Math.Max(s1, Math.Max(s2, s3))
	Return th * Math.Sqrt(1 + s * s)
End Function
Sub OctaLoftT(cd As PartComponentDefinition, xa As Double, xb As Double, th As Double, extra As Double, n As Integer, op As PartFeatureOperationEnum)
	Dim oc As ObjectCollection = ThisApplication.TransientObjects.CreateObjectCollection()
	For k As Integer = 0 To n
		Dim x As Double = xa + (xb - xa) * k / n
		Dim sk As PlanarSketch = cd.Sketches.Add(PlaneX(cd, x))
		AddOcta(sk, x, x, SecT(x, th) + extra)
		oc.Add(sk.Profiles.AddForSolid())
	Next
	cd.Features.LoftFeatures.Add(cd.Features.LoftFeatures.CreateLoftDefinition(oc, op))
End Sub

' вписать деталь во внутренний объём гондолы (зазор d от наружного обвода) на участке xa…xb
Sub FitInPod(cd As PartComponentDefinition, xa As Double, xb As Double, d As Double)
	OctaLoft(cd, xa, xb, d, Math.Max(2, CInt((xb - xa) / 20)), PartFeatureOperationEnum.kIntersectOperation, False)
End Sub

' ---------- ложемент передней АКБ на направляющих Ø6 (y ±45, z 8) ----------
' ред. 6.4: ложемент неподвижен, x = 396 (было 495) — ЦТ ≈ 801 мм, запас устойчивости ≈ 11 % САХ при 4412 и V 650/44.
' АКБ ставится сверху через новый люк Л0 (S2, 340…440); ложемент держат направляющие Ø6 (опора x 337…349 + шпангоут Ш2)
' и 2 винта M3×30 через борт S2 (отверстия Ø3,4 в обшивке) в приливы ложемента и направляющие.
Sub MakeCradleF()
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim c As Double = 396
	Box(cd, c - 45, c + 45, -66, 66, 14.3, 17.3, PartFeatureOperationEnum.kNewBodyOperation)
	Box(cd, c - 45, c - 42, -66, 66, 17.3, 42, PartFeatureOperationEnum.kJoinOperation)
	Box(cd, c + 42, c + 45, -66, 66, 17.3, 42, PartFeatureOperationEnum.kJoinOperation)
	Box(cd, c - 45, c + 45, 63, 66, 17.3, 32, PartFeatureOperationEnum.kJoinOperation)
	Box(cd, c - 45, c + 45, -66, -63, 17.3, 32, PartFeatureOperationEnum.kJoinOperation)
	FitInPod(cd, c - 50, c + 50, 8.5)
	Cyl(cd, "X", c, 45, 8, 12.6, 0, 60, PartFeatureOperationEnum.kJoinOperation)
	Cyl(cd, "X", c, -45, 8, 12.6, 0, 60, PartFeatureOperationEnum.kJoinOperation)
	For Each sy As Double In New Double() {1, -1}     ' ред. 6.4: приливы под винты от рельса до обшивки
		Box(cd, c - 8, c + 8, Math.Min(sy * 45, sy * 75), Math.Max(sy * 45, sy * 75), 3, 13, PartFeatureOperationEnum.kJoinOperation)
	Next
	FitInPod(cd, c - 50, c + 50, 2.4)
	Cyl(cd, "X", c, 45, 8, 6.3, 0, 62, PartFeatureOperationEnum.kCutOperation)
	Cyl(cd, "X", c, -45, 8, 6.3, 0, 62, PartFeatureOperationEnum.kCutOperation)
	Cyl(cd, "Y", c, 0, 8, 2.5, 0, 160, PartFeatureOperationEnum.kCutOperation)   ' винты-фиксаторы M3×30 через борт в рельсы
	For Each sy As Double In New Double() {1, -1}
		Box(cd, c - 15, c + 15, sy * 54 - 2, sy * 54 + 2, 13, 18, PartFeatureOperationEnum.kCutOperation)   ' прорези ремня
	Next
	SavePart(doc, "Lozhement_AKB_pered_ASA", True)
End Sub

' ---------- ред. 6.4: передняя опора направляющих АКБ (x 337…349), вклеивается в низ S2 ----------
Sub MakeRailSupport()
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Box(cd, 337, 349, -62, 62, 1, 16, PartFeatureOperationEnum.kNewBodyOperation)
	FitInPod(cd, 332, 354, 2.0)
	Cyl(cd, "X", 343, 45, 8, 6.1, 0, 20, PartFeatureOperationEnum.kCutOperation)
	Cyl(cd, "X", 343, -45, 8, 6.1, 0, 20, PartFeatureOperationEnum.kCutOperation)
	Box(cd, 332, 354, -30, 30, 9, 20, PartFeatureOperationEnum.kCutOperation)   ' облегчение / проход жгута
	SavePart(doc, "Opora_napravl_AKB_ASA", True)
End Sub

' ---------- подвес задней АКБ на балке: верхняя плита, направляющие, упор; АКБ притягивается ремнями ----------
Sub MakeCradleR()
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Box(cd, 918, 1004, -70, 70, 121, 124, PartFeatureOperationEnum.kNewBodyOperation)
	Box(cd, 918, 920, -66, 66, 60, 121, PartFeatureOperationEnum.kJoinOperation)
	Box(cd, 920, 1004, 63.5, 66, 95, 121, PartFeatureOperationEnum.kJoinOperation)
	Box(cd, 920, 1004, -66, -63.5, 95, 121, PartFeatureOperationEnum.kJoinOperation)
	Box(cd, 940, 1000, -6, 6, 124, 150, PartFeatureOperationEnum.kJoinOperation)
	Cyl(cd, "X", 947.5, 0, ZB, 33, 0, 15, PartFeatureOperationEnum.kJoinOperation)
	Cyl(cd, "X", 992.5, 0, ZB, 33, 0, 15, PartFeatureOperationEnum.kJoinOperation)
	FitInPod(cd, 916, 1006, 2.6)
	Cyl(cd, "X", 970, 0, ZB, 25.2, 0, 70, PartFeatureOperationEnum.kCutOperation)
	For Each xx As Double In New Double() {947.5, 992.5}
		Cyl(cd, "Z", xx, 0, ZB + 10, 3.2, 0, 12, PartFeatureOperationEnum.kCutOperation)
	Next
	For Each sy As Double In New Double() {1, -1}
		Box(cd, 935, 960, sy * 67.5 - 1.5, sy * 67.5 + 1.5, 119, 126, PartFeatureOperationEnum.kCutOperation)
		Box(cd, 972, 997, sy * 67.5 - 1.5, sy * 67.5 + 1.5, 119, 126, PartFeatureOperationEnum.kCutOperation)
	Next
	SavePart(doc, "Podves_AKB_zad_ASA", True)
End Sub
' ---------- плита авионики в носу S1b (x 135…212): полётник 30,5 × 30,5 ----------
Sub MakeAvionics()
	' ред. 7: плита под Pixhawk 6C (84,8 × 44 × 12,4) поперёк, центр x 175; спереди датчик ПВД MS4525DO (x 139…151), сзади приёмник ELRS (x 199…209)
	' полка z 55…58, y ±48, на двух рёбрах, вклеенных в нижние скосы S1b; доступ — снять нос S1a (4 × M3)
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Box(cd, 135, 212, -48, 48, 55, 58, PartFeatureOperationEnum.kNewBodyOperation)
	Box(cd, 135, 212, -33, -30, 0, 58, PartFeatureOperationEnum.kJoinOperation)
	Box(cd, 135, 212, 30, 33, 0, 58, PartFeatureOperationEnum.kJoinOperation)
	FitInPod(cd, 135, 212, 2.4)
	' 4 × M3 под демпферную площадку полётника (или двусторонний вспененный скотч)
	For Each xx As Double In New Double() {158, 192}
		For Each dy As Double In New Double() {-38, 38}
			Cyl(cd, "Z", xx, dy, 56.5, 3.2, 0, 6, PartFeatureOperationEnum.kCutOperation)
		Next
	Next
	' прорези 3,5 × 1,8 под стяжки: датчик ПВД (x 139,5/151), полётник (x 175, y ±45), приёмник (x 198,5/208,5)
	For Each xx As Double In New Double() {139.5, 151, 198.5, 208.5}
		For Each dy As Double In New Double() {-25.5, 25.5}
			Box(cd, xx - 1.75, xx + 1.75, dy - 0.9, dy + 0.9, 54, 59, PartFeatureOperationEnum.kCutOperation)
		Next
	Next
	For Each dy As Double In New Double() {-45, 45}
		Box(cd, 173.25, 176.75, dy - 0.9, dy + 0.9, 54, 59, PartFeatureOperationEnum.kCutOperation)
	Next
	SavePart(doc, "Plita_avioniki_ASA", True)
End Sub
' ---------- основание мачты GPS на балке (x 1072), гнездо Ø8 вверх ----------
Sub MakeGpsBase()
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Cyl(cd, "X", 1072, 0, ZB, 33, 0, 20, PartFeatureOperationEnum.kNewBodyOperation)
	Cyl(cd, "Z", 1072, 0, 178, 16, 0, 12, PartFeatureOperationEnum.kJoinOperation)   ' воротник выходит через отверстие Ø16,6 в S5
	Cyl(cd, "X", 1072, 0, ZB, 25.2, 0, 20.02, PartFeatureOperationEnum.kCutOperation)
	Cyl(cd, "Z", 1072, 0, 178.5, 8.1, 0, 11, PartFeatureOperationEnum.kCutOperation)
	SavePart(doc, "Osnovanie_machty_GPS_ASA", True)
End Sub
Sub MakeGpsTop()
	' ред. 7: мачта L150 — держатель на 60 мм выше (площадка z 325…328)
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Cyl(cd, "Z", 1072, 0, 326.5, 50, 0, 3, PartFeatureOperationEnum.kNewBodyOperation)
	Cyl(cd, "Z", 1072, 0, 318, 16, 0, 14, PartFeatureOperationEnum.kJoinOperation)
	Cyl(cd, "Z", 1072, 0, 316, 8.1, 0, 14, PartFeatureOperationEnum.kCutOperation)
	For Each dy As Double In New Double() {-17, 17}
		Cyl(cd, "Z", 1072, dy, 326.5, 3.2, 0, 4, PartFeatureOperationEnum.kCutOperation)
	Next
	SavePart(doc, "Derzhatel_GPS_ASA", True)
End Sub
' ---------- втулка Ø25/Ø20 L30 (лонжерон консоли в гильзе), 4 шт ----------
Sub MakeBushing()
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Cyl(cd, "Y", 796, 625, 175, 24.9, 20.15, 30, PartFeatureOperationEnum.kNewBodyOperation)   ' ред. 6.3: втулки y 610–640 и 760–790 (за концом штыка)
	SavePart(doc, "Vtulka_D25_D20_L30_ASA", True)
End Sub

' ---------- рамки-упоры люков: полоса 3 мм под обшивкой вдоль кромки проёма, 6 мм внутрь и наружу ----------
Sub MakeLip(idx As Integer, name As String, x0 As Double, x1 As Double, th As Double)
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim ha As Double, hb As Double, w As Double
	If idx = 2 Then ha = 340 : hb = 440 : w = 65
	If idx = 3 Then ha = 460 : hb = 640 : w = 65
	If idx = 4 Then ha = 688 : hb = 922 : w = 88
	If idx = 5 Then ha = 937 : hb = 1025 : w = 65
	Dim xa As Double = Math.Max(x0, ha - 8), xb As Double = Math.Min(x1, hb + 8)
	Dim n As Integer = Math.Max(2, CInt((xb - xa) / 3))
	' смещение по сечению = толщина обшивки / cos(уклона поверхности) + 0,1 (на сужении S5 до 2,3 мм)
	OctaLoftT(cd, xa, xb, th, 0.1, n, PartFeatureOperationEnum.kNewBodyOperation)
	OctaLoftT(cd, xa - 0.5, xb + 0.5, th, 3.1, n, PartFeatureOperationEnum.kCutOperation)
	If idx = 2 Then   ' ред. 6.4: Л0 — передняя полоса 334…348, задняя 436…443 (до фланца Ш2); просвет 88 под АКБ длиной 80
		Box(cd, 334, 443, -(w + 8), w + 8, 165, 200, PartFeatureOperationEnum.kIntersectOperation)
		Box(cd, 348, 436, -(w + 15), w + 15, 165, 200, PartFeatureOperationEnum.kCutOperation)
	ElseIf idx = 3 Then
		Box(cd, 457, 648, -(w + 8), w + 8, 165, 200, PartFeatureOperationEnum.kIntersectOperation)
		Box(cd, 468, 632, -(w + 15), w + 15, 165, 200, PartFeatureOperationEnum.kCutOperation)   ' только передняя и задняя полосы — проём 130 не сужается
	ElseIf idx = 4 Then
		Box(cd, 687, 923, -(w + 6), w + 6, -10, 45, PartFeatureOperationEnum.kIntersectOperation)
		Box(cd, 686, 924, -(w - 6), w - 6, -10, 45, PartFeatureOperationEnum.kCutOperation)   ' только боковые полосы — длина 234 под груз 230
	Else
		Dim m As Integer = 12
		For pass As Integer = 0 To 1
			Dim xs(2 * m + 1) As Double, ys(2 * m + 1) As Double, zs(2 * m + 1) As Double
			Dim e0 As Double = If(pass = 0, 937, 936), e1 As Double = If(pass = 0, 1037, 1025)
			For k As Integer = 0 To m
				Dim x As Double = e0 + (e1 - e0) * k / m
				xs(k) = x : ys(k) = 0 : zs(k) = BotZ(x) - 5
				xs(2 * m + 1 - k) = x : ys(2 * m + 1 - k) = 0 : zs(2 * m + 1 - k) = BotZ(x) + 45
			Next
			Dim s3 As PlanarSketch = cd.Sketches.Add(cd.WorkPlanes.Item(2))
			Poly(s3, xs, ys, zs)
			Ext(cd, s3, If(pass = 0, PartFeatureOperationEnum.kIntersectOperation, PartFeatureOperationEnum.kCutOperation), If(pass = 0, 2 * (w + 8), 2 * w))   ' полосы только снаружи проёма: АКБ 126 проходит
		Next
	End If
	' ---- ред. 6.5: приливы под термовставки M3 (отверстие Ø4,0) для винтов крышки ----
	Dim jn As PartFeatureOperationEnum = PartFeatureOperationEnum.kJoinOperation
	Dim ct As PartFeatureOperationEnum = PartFeatureOperationEnum.kCutOperation
	If idx = 2 Or idx = 3 Then
		Dim pads()() As Double
		If idx = 2 Then
			pads = New Double()() {New Double() {337.5, 348, 343.5}}                                   ' Л0: спереди (сзади — язычки крышки)
		Else
			pads = New Double()() {New Double() {457.5, 468, 464}, New Double() {632, 642.5, 636}}   ' Л1: спереди и сзади
		End If
		For Each pd As Double() In pads
			Dim ztop As Double = Math.Max(TopZ(pd(0) - 1), TopZ(pd(1) + 1))
			For Each yy As Double In New Double() {-40, 40}
				Box(cd, pd(0), pd(1), yy - 6, yy + 6, ztop - 11.4, ztop + 5, jn)
			Next
		Next
		OctaLoftT(cd, xa, xb, th, 0.1, n, PartFeatureOperationEnum.kIntersectOperation)   ' подрезать приливы по обшивке
		For Each pd As Double() In pads
			For Each yy As Double In New Double() {-40, 40}
				Cyl(cd, "Z", pd(2), yy, TopZ(pd(2)) - 4.8, 4.0, 0, 6.6, ct)
			Next
		Next
		If idx = 2 Then   ' пазы под язычки крышки Л0 (x 436,5…444,5, глубина до 3,8 от наружной поверхности)
			For Each yr As Double() In New Double()() {New Double() {-47, -21}, New Double() {21, 47}}
				Box(cd, 436.5, 444.5, yr(0), yr(1), 186.2, 200, ct)
			Next
		End If
	ElseIf idx = 4 Or idx = 5 Then
		' приливы на нижних скосах: Л2 — 3 × 2 (x 725/805/885, |y| 84), Л3 — 2 × 2 (x 950/1005, |y| 74)
		Dim pxs() As Double = If(idx = 4, New Double() {725, 805, 885}, New Double() {950, 1005})
		Dim ya As Double = If(idx = 4, 84.0, 74.0), hu As Double = If(idx = 4, 6.0, 4.0)
		Dim hx As Double = If(idx = 4, 7.0, 6.5), dn As Double = If(idx = 4, 11.0, 8.0)
		For Each xx As Double In pxs
			For Each sy As Integer In New Integer() {1, -1}
				Dim zc As Double = LowChamZ(xx, ya)
				Dim nyo As Double = sy * 0.70711, nzo As Double = -0.70711   ' наружная нормаль скоса
				Dim uy As Double = sy * 0.70711, uz As Double = 0.70711      ' вдоль скоса
				Dim sk As PlanarSketch = cd.Sketches.Add(PlaneX(cd, xx))
				Dim qy() As Double = {sy * ya - (-2) * nyo - hu * uy, sy * ya - (-2) * nyo + hu * uy, sy * ya - dn * nyo + hu * uy, sy * ya - dn * nyo - hu * uy}
				Dim qz() As Double = {zc - (-2) * nzo - hu * uz, zc - (-2) * nzo + hu * uz, zc - dn * nzo + hu * uz, zc - dn * nzo - hu * uz}
				Dim qx() As Double = {xx, xx, xx, xx}
				Poly(sk, qx, qy, qz)
				Ext(cd, sk, jn, 2 * hx)
			Next
		Next
		OctaLoftT(cd, xa, xb, th, 0.1, n, PartFeatureOperationEnum.kIntersectOperation)   ' подрезать приливы по обшивке
		For Each xx As Double In pxs
			For Each sy As Integer In New Integer() {1, -1}
				Dim s0 As Double = If(idx = 4, -8.1, -SecT(xx, th) - 0.1 - 4.5)
				Dim s1 As Double = If(idx = 4, -1.5, -1.0)
				CylYZ(cd, xx, sy * ya, LowChamZ(xx, ya), If(sy > 0, -45.0, -135.0), s0, s1, 2.0, ct)   ' Ø4,0 под вставку M3
			Next
		Next
	End If
	SavePart(doc, name, True)
End Sub
Function LowChamZ(x As Double, ya As Double) As Double
	Dim ys() As Double = Nothing, zs() As Double = Nothing
	Octa(x, 0, ys, zs)
	Return zs(0) + (ya - ys(0)) * (zs(1) - zs(0)) / (ys(1) - ys(0))
End Function

' ---------- ред. 6.5: ложементы регуляторов (крепление стяжками 2,5 мм, прорези 3,5 × 1,8) ----------
' передний: в Г2 на трубе Ø20 над ней, x 616…708 (регулятор x 618…704), 2 шт. — для правой и левой гондолы
Sub MakeEscTrayF()
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim jn As PartFeatureOperationEnum = PartFeatureOperationEnum.kJoinOperation
	Dim ct As PartFeatureOperationEnum = PartFeatureOperationEnum.kCutOperation
	' ред. 7.4: полка выше на 7,5 мм (верх ZT + 21): регулятор 84×35×20 верхом заподлицо с окном Г2 (z 195,5)
	Box(cd, 616, 708, YN - 17, YN + 17, ZT + 18.5, ZT + 21, PartFeatureOperationEnum.kNewBodyOperation)
	Box(cd, 616, 628, YN - 13.2, YN + 13.2, ZT, ZT + 19, jn)
	Box(cd, 696, 708, YN - 13.2, YN + 13.2, ZT, ZT + 19, jn)
	Cyl(cd, "X", 662, YN, ZT, 20.5, 0, 96, ct)
	Cyl(cd, "X", 662, YN, ZN, 55.2, 0, 94, PartFeatureOperationEnum.kIntersectOperation)   ' вписать в Г2 (внутр. R 28,4)
	For Each xx As Double In New Double() {622, 702, 640, 684}   ' 622/702 — стяжки на трубу, 640/684 — на регулятор
		For Each dy As Double In New Double() {-15, 15}
			Box(cd, xx - 1.75, xx + 1.75, YN + dy - 0.9, YN + dy + 0.9, ZT + 17.5, ZT + 22, ct)
		Next
	Next
	SavePart(doc, "Lozhement_ESC_gondoly_ASA", True)
End Sub
' задний: под балкой Ø25, x 1158…1248 (регулятор на стяжках снизу полки)
Sub MakeEscTrayR()
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim jn As PartFeatureOperationEnum = PartFeatureOperationEnum.kJoinOperation
	Dim ct As PartFeatureOperationEnum = PartFeatureOperationEnum.kCutOperation
	Box(cd, 1158, 1248, -18, 18, ZB - 17, ZB - 14.5, PartFeatureOperationEnum.kNewBodyOperation)
	Box(cd, 1158, 1170, -15.5, 15.5, ZB - 15, ZB, jn)
	Box(cd, 1236, 1248, -15.5, 15.5, ZB - 15, ZB, jn)
	Cyl(cd, "X", 1203, 0, ZB, 25.5, 0, 92, ct)
	For Each xx As Double In New Double() {1164, 1242, 1182, 1224}
		For Each dy As Double In New Double() {-16, 16}
			Box(cd, xx - 1.75, xx + 1.75, dy - 0.9, dy + 0.9, ZB - 18, ZB - 13.5, ct)
		Next
	Next
	SavePart(doc, "Lozhement_ESC_zadniy_ASA", True)
End Sub

' ---------- ред. 7: полка питания в S3 (под люком Л1): модуль питания Holybro PM08-CAN (45×41×26) и 2 × UBEC (55×25×12) ----------
' полка z 60…63, x 475…635, y ±60, на двух рёбрах y ±30…33 (вклеить в днище S3); направляющие АКБ (y ±45, z 8) проходят под полкой
Sub MakePowerShelf()
	Dim doc As PartDocument = NewPart()
	Dim cd As PartComponentDefinition = doc.ComponentDefinition
	Dim ct As PartFeatureOperationEnum = PartFeatureOperationEnum.kCutOperation
	Box(cd, 475, 635, -60, 60, 60, 62.5, PartFeatureOperationEnum.kNewBodyOperation)
	Box(cd, 475, 635, -32.5, -30, 0, 62.5, PartFeatureOperationEnum.kJoinOperation)
	Box(cd, 475, 635, 30, 32.5, 0, 62.5, PartFeatureOperationEnum.kJoinOperation)
	FitInPod(cd, 475, 635, 2.4)
	For Each xx As Double In New Double() {505, 555, 605}      ' окна облегчения в рёбрах (рамка 8 мм)
		Box(cd, xx - 21, xx + 21, -40, 40, 10, 52, ct)
	Next
	Box(cd, 530, 541, -40, 40, 59, 64, ct)                     ' окно в полке между PM и BEC (провода вниз)
	For Each xx As Double In New Double() {490, 520}            ' PM08 x 482…527: стяжки
		For Each dy As Double In New Double() {-23.5, 23.5}
			Box(cd, xx - 1.75, xx + 1.75, dy - 0.9, dy + 0.9, 59, 64, ct)
		Next
	Next
	For Each xx As Double In New Double() {552, 595}            ' BEC 1 (y +2…+27) и BEC 2 (y −27…−2), x 545…600
		For Each dy As Double In New Double() {-28.5, 0, 28.5}
			Box(cd, xx - 1.75, xx + 1.75, dy - 0.9, dy + 0.9, 59, 64, ct)
		Next
	Next
	For Each xx As Double In New Double() {612, 625}            ' отверстия под жгуты Ø10
		Cyl(cd, "Z", xx, 0, 61.5, 10, 0, 6, ct)
	Next
	SavePart(doc, "Polka_pitaniya_ASA", True)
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
