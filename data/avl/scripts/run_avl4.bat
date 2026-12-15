@echo off
cd /d "%~dp0"
del /q q_*.txt avl_log4.txt 2>nul
"%~dp0avl352.exe" < avl_cmds4.txt > avl_log4.txt
echo done > avl4_done.txt
