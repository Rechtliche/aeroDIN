@echo off
cd /d "%~dp0"
del /q r_*.txt avl_log3.txt 2>nul
"%~dp0avl352.exe" < avl_cmds3.txt > avl_log3.txt
