' VTOL tilt-tri, ред. 7.2 — цельный сплошной макет всего БВС для печати в уменьшенном масштабе.
' Делает Shrinkwrap (Упрощение) всей сборки в ОДНО твёрдое тело:
'   - все детали сливаются без швов (точная CAD-поверхность, без вокселей);
'   - все внутренние полости заливаются (нет тонких стенок, которые слайсер выкидывает);
'   - отверстия и торцы трубок заливаются (иначе карбоновые трубки в масштабе 1:9,3 станут стенкой 0,1 мм).
' Результат:
'   Рабочий стол\VTOL\1_Model\VTOL_rev7_maket_shrinkwrap.ipt
'   Рабочий стол\VTOL\1_Model\Sborka_STEP_STL\VTOL_rev7_maket_shrinkwrap_1-1.stl  (натуральный размер, мм, высокое разрешение)
' Масштаб 1:9,3 и поворот на 45° под стол P1S делаются потом (в слайсере или скриптом) — геометрия не портится.
Class ThisRule

Sub Main()
	Dim docs As String = System.IO.Path.Combine(System.Environment.GetFolderPath(System.Environment.SpecialFolder.DesktopDirectory), "VTOL", "1_Model")
	Dim dl As String = System.IO.Path.Combine(System.Environment.GetFolderPath(System.Environment.SpecialFolder.UserProfile), "Downloads")
	Dim asmPath As String = System.IO.Path.Combine(docs, "VTOL_rev6_sborka.iam")
	Dim iptPath As String = System.IO.Path.Combine(System.IO.Path.GetDirectoryName(asmPath), "VTOL_rev7_maket_shrinkwrap.ipt")
	Dim outDir As String = System.IO.Path.Combine(docs, "Sborka_STEP_STL")
	System.IO.Directory.CreateDirectory(outDir)
	Dim stlPath As String = System.IO.Path.Combine(outDir, "VTOL_rev7_maket_shrinkwrap_1-1.stl")

	' сборка должна быть сохранена — Shrinkwrap берёт файл с диска
	Dim asm As AssemblyDocument = Nothing
	For Each od As Document In ThisApplication.Documents
		If od.DocumentType = DocumentTypeEnum.kAssemblyDocumentObject AndAlso String.Equals(od.FullFileName, asmPath, StringComparison.OrdinalIgnoreCase) Then asm = od : Exit For
	Next
	If asm Is Nothing Then asm = ThisApplication.Documents.Open(asmPath, False)
	If asm.Dirty Then asm.Save()

	' закрыть старый результат, если открыт
	For Each od As Document In ThisApplication.Documents
		If String.Equals(od.FullFileName, iptPath, StringComparison.OrdinalIgnoreCase) Then od.Close(True) : Exit For
	Next

	Dim part As PartDocument = ThisApplication.Documents.Add(DocumentTypeEnum.kPartDocumentObject, ThisApplication.FileManager.GetTemplateFile(DocumentTypeEnum.kPartDocumentObject, SystemOfMeasureEnum.kMetricSystemOfMeasure), True)
	Dim pdef As PartComponentDefinition = part.ComponentDefinition
	Dim sw As ShrinkwrapDefinition = pdef.ReferenceComponents.ShrinkwrapComponents.CreateDefinition(asmPath)
	sw.DeriveStyle = DerivedComponentStyleEnum.kDeriveAsSingleBodyNoSeams
	sw.RemoveInternalParts = True
	sw.RemoveAllInternalVoids = True
	Try : sw.RemoveHolesStyle = ShrinkwrapRemoveStyleEnum.kShrinkwrapRemoveAll : Catch : End Try
	Try : sw.CreateIndependentBodiesOnFailedBoolean = True : Catch : End Try
	Try : sw.BreakLink = True : Catch : End Try

	Dim msg As String = ""
	Dim t0 As DateTime = DateTime.Now
	ThisApplication.StatusBarText = "VTOL макет: Shrinkwrap всей сборки — это может занять несколько минут..."
	Try
		pdef.ReferenceComponents.ShrinkwrapComponents.Add(sw)
	Catch ex As Exception
		' если слияние без швов не прошло — со швами (тело всё равно одно, полости залиты)
		sw.DeriveStyle = DerivedComponentStyleEnum.kDeriveAsSingleBodyWithSeams
		pdef.ReferenceComponents.ShrinkwrapComponents.Add(sw)
		msg &= "Без швов не слилось, сделано со швами." & vbCrLf
	End Try
	part.Update()
	If System.IO.File.Exists(iptPath) Then System.IO.File.Delete(iptPath)
	part.SaveAs(iptPath, False)

	Dim nb As Integer = pdef.SurfaceBodies.Count
	Dim nSolid As Integer = 0
	For Each b As SurfaceBody In pdef.SurfaceBodies
		If b.IsSolid Then nSolid += 1
	Next

	ExportStl(part, stlPath)
	Dim mb As Double = New System.IO.FileInfo(stlPath).Length / 1048576.0
	MessageBox.Show(msg & "Тел: " & nb & " (твёрдых " & nSolid & ")" & vbCrLf & _
		"Время: " & Math.Round((DateTime.Now - t0).TotalMinutes, 1) & " мин" & vbCrLf & _
		"IPT: " & iptPath & vbCrLf & "STL 1:1: " & stlPath & " (" & Math.Round(mb, 1) & " МБ)", "VTOL ред. 7.2 — макет Shrinkwrap")
End Sub

Sub ExportStl(doc As Document, path As String)
	Dim ad As TranslatorAddIn = ThisApplication.ApplicationAddIns.ItemById("{533E9A98-FC3B-11D4-8E7E-0010B541CD80}")
	Dim ctx As TranslationContext = ThisApplication.TransientObjects.CreateTranslationContext()
	ctx.Type = IOMechanismEnum.kFileBrowseIOMechanism
	Dim opt As NameValueMap = ThisApplication.TransientObjects.CreateNameValueMap()
	If ad.HasSaveCopyAsOptions(doc, ctx, opt) Then
		opt.Value("ExportUnits") = 5      ' мм
		opt.Value("Resolution") = 0       ' высокое
		opt.Value("OutputFileType") = 0   ' двоичный
	End If
	Dim dm As DataMedium = ThisApplication.TransientObjects.CreateDataMedium()
	If System.IO.File.Exists(path) Then System.IO.File.Delete(path)
	dm.FileName = path
	ad.SaveCopyAs(doc, ctx, opt, dm)
End Sub
End Class
