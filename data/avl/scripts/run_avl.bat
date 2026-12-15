@echo off
cd /d "%~dp0"
del /q st_*.txt ft_*.txt fs_*.txt avl_log.txt 2>nul
"%~dp0avl352.exe" < avl_cmds.txt > avl_log.txt
