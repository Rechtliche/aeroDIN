@echo off
cd /d "%~dp0"
del /q s_g*.txt avl_log5.txt 2>nul
"%~dp0avl352.exe" < avl_cmds5.txt > avl_log5.txt
echo done > avl5_done.txt
