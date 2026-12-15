' VTOL — проверка: все детали открытой сборки берутся из Рабочий стол\VTOL\1_Model (а не из старых папок)
Class ThisRule
Sub Main()
	Dim m As String = System.IO.Path.Combine(System.Environment.GetFolderPath(System.Environment.SpecialFolder.DesktopDirectory), "VTOL", "1_Model")
	Dim asm As AssemblyDocument = Nothing
	If ThisApplication.ActiveDocument IsNot Nothing AndAlso ThisApplication.ActiveDocument.DocumentType = DocumentTypeEnum.kAssemblyDocumentObject Then asm = ThisApplication.ActiveDocument
	If asm Is Nothing Then asm = ThisApplication.Documents.Open(System.IO.Path.Combine(m, "VTOL_rev6_sborka.iam"), True)
	Dim ok As Integer = 0, bad As New System.Text.StringBuilder, nb As Integer = 0
	For Each d As Document In asm.AllReferencedDocuments
		If d.FullFileName.StartsWith(m, StringComparison.OrdinalIgnoreCase) Then
			ok += 1
		Else
			nb += 1 : If nb <= 15 Then bad.AppendLine(d.FullFileName)
		End If
	Next
	MessageBox.Show("Сборка: " & asm.FullFileName & vbCrLf & "Деталей из 1_Model: " & ok & vbCrLf & "Из других папок: " & nb & vbCrLf & bad.ToString(), "VTOL — проверка ссылок")
End Sub
End Class
