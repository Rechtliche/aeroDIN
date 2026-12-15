@echo off
cd /d "%~dp0"
del /q st_full_*.txt fs_full_*.txt eig_*.txt st_x*.txt avl_log2.txt 2>nul
"%~dp0avl352.exe" < avl_cmds2.txt > avl_log2.txt
