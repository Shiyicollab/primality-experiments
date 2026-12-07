param(
 [Parameter(Mandatory=$true)][ValidateSet('rectangle','all_k','number_bound')][string]$Case,
 [Parameter(Mandatory=$true)][string]$OutputDirectory,
 [int]$Threads=12,
 [switch]$SmallCheck
)
$ErrorActionPreference='Stop'
Add-Type -Path @((Join-Path $PSScriptRoot 'TraceArithmetic.cs'),(Join-Path $PSScriptRoot 'ParallelScanner.cs'))
[ParallelScanner]::Run($Case,$Threads,$OutputDirectory,$SmallCheck.IsPresent)
