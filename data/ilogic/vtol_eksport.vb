' VTOL tilt-tri, ред. 7.4 — экспорт всей сборки в Рабочий стол\VTOL\1_Model\Sborka_STEP_STL
'  STEP (AP214), STL одним файлом и STL по каждой детали (в осях самолёта). Заменяет vtol_rev6_komplekt.vb:
'  отдельный «комплект» больше не нужен — папка Рабочий стол\VTOL и есть комплект.
Class ThisRule
Private sb As New System.Text.StringBuilder
Sub Main()
	Dim m As String = System.IO.Path.Combine(System.Environment.GetFolderPath(System.Environment.SpecialFolder.DesktopDirectory), "VTOL", "1_Model")
	Dim d2 As String = System.IO.Path.Combine(m, "Sborka_STEP_STL")
	Dim d2s As String = System.IO.Path.Combine(d2, "STL_po_detalyam")
	System.IO.Directory.CreateDirectory(d2s)
	Dim asmPath As String = System.IO.Path.Combine(m, "VTOL_rev6_sborka.iam")
	Try
		Dim asm As AssemblyDocument = Nothing
		For Each od As Document In ThisApplication.Documents
			If od.DocumentType = DocumentTypeEnum.kAssemblyDocumentObject AndAlso String.Equals(od.FullFileName, asmPath, StringComparison.OrdinalIgnoreCase) Then asm = od : Exit For
		Next
		If asm Is Nothing Then asm = ThisApplication.Documents.Open(asmPath, True)
		If asm.Dirty Then asm.Save()
		Try
			ExportStep(asm, System.IO.Path.Combine(d2, "VTOL_rev6_sborka.stp"))
			sb.AppendLine("STEP — OK")
		Catch ex As Exception
			sb.AppendLine("STEP: ОШИБКА " & ex.Message)
		End Try
		Try
			ExportStlAsm(asm, System.IO.Path.Combine(d2, "VTOL_rev6_sborka.stl"), 0)
			For Each f As String In System.IO.Directory.GetFiles(d2s, "*.stl")
				System.IO.File.Delete(f)
			Next
			ExportStlAsm(asm, System.IO.Path.Combine(d2s, "VTOL_rev6.stl"), 1)
			sb.AppendLine("STL одним файлом и по деталям — OK (" & System.IO.Directory.GetFiles(d2s, "*.stl").Length & " файлов)")
		Catch ex As Exception
			sb.AppendLine("STL: ОШИБКА " & ex.Message)
		End Try
	Catch ex As Exception
		sb.AppendLine("Сборка: ОШИБКА " & ex.Message)
	End Try
	MessageBox.Show(sb.ToString() & vbCrLf & d2, "VTOL ред. 7.4 — экспорт сборки")
End Sub
Sub ExportStep(doc As Document, path As String)
	Dim ad As TranslatorAddIn = ThisApplication.ApplicationAddIns.ItemById("{90AF7F40-0C01-11D5-8E83-0010B541CD80}")
	Dim ctx As TranslationContext = ThisApplication.TransientObjects.CreateTranslationContext()
	ctx.Type = IOMechanismEnum.kFileBrowseIOMechanism
	Dim opt As NameValueMap = ThisApplication.TransientObjects.CreateNameValueMap()
	If ad.HasSaveCopyAsOptions(doc, ctx, opt) Then opt.Value("ApplicationProtocolType") = 3
	Dim dm As DataMedium = ThisApplication.TransientObjects.CreateDataMedium()
	If System.IO.File.Exists(path) Then System.IO.File.Delete(path)
	dm.FileName = path
	ad.SaveCopyAs(doc, ctx, opt, dm)
End Sub
Sub ExportStlAsm(doc As Document, path As String, fstruct As Integer)
	Dim ad As TranslatorAddIn = ThisApplication.ApplicationAddIns.ItemById("{533E9A98-FC3B-11D4-8E7E-0010B541CD80}")
	Dim ctx As TranslationContext = ThisApplication.TransientObjects.CreateTranslationContext()
	ctx.Type = IOMechanismEnum.kFileBrowseIOMechanism
	Dim opt As NameValueMap = ThisApplication.TransientObjects.CreateNameValueMap()
	If ad.HasSaveCopyAsOptions(doc, ctx, opt) Then
		opt.Value("ExportUnits") = 5
		opt.Value("Resolution") = 0
		opt.Value("OutputFileType") = 0
		opt.Value("ExportFileStructure") = fstruct
	End If
	Dim dm As DataMedium = ThisApplication.TransientObjects.CreateDataMedium()
	If System.IO.File.Exists(path) Then System.IO.File.Delete(path)
	dm.FileName = path
	ad.SaveCopyAs(doc, ctx, opt, dm)
End Sub
End Class
