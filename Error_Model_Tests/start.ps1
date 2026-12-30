<#
Starts a codec test in the UNACORM Docker container, in the background.

    .\start.ps1                                     choose a file from a list
    .\start.ps1 -File Claude_Monet_Impression.jpg   start with this file
    .\start.ps1 -Status                             show the progress
    .\start.ps1 -Stop                               stop after the current run
    .\start.ps1 -Resume <folder in results>         continue a stopped test
    .\start.ps1 -Resume <folder> -PlotOnly          only redraw the graphs
    .\start.ps1 -Check                              check the test scripts

Put your files into Custom_Data. Results go to Error_Model_Tests\results.

More options:
    -Runs 3         rounds. In every round, each codec runs once at every level
    -MaxHours 8     no new run starts after this time
    -Seed 1         the same seed repeats exactly the same errors
    -Codecs, -Models, -Multipliers, -Years    lists separated by commas,
                    in quotes, e.g. -Codecs "RaptorCode,DNA_Aeon"
                    models: original, ts_tv, markov (default), mesa, uniform
    -Timeout 10     limit in minutes for encoding and for decoding, all codecs
    -MaxMemoryGB 12 a codec that uses more memory is stopped
    -AeonThreads 2  sequences that DNA_Aeon decodes at the same time. Fewer need
                    less memory but more time (default: 8, its own setting)
    -MesaMaxMinutes 3   leave MESA out for codecs that need longer per run
    -NoMesa         start no (more) MESA runs, also with -Resume
    -Strict         graphs count only bit-for-bit identical files
#>
param(
    [string]$File, [string]$Resume,
    [switch]$Status, [switch]$Stop, [switch]$PlotOnly, [switch]$Check, [switch]$Strict, [switch]$NoMesa,
    [int]$Runs = 3, [double]$MaxHours = 8, [int]$Seed = 1,
    [string]$Codecs, [string]$Models, [string]$Multipliers, [string]$Years,
    [double]$Timeout = 10, [double]$MaxMemoryGB = 12, [int]$AeonThreads = 0, [double]$MesaMaxMinutes = 3
)

$Container = "unacorm-local"
$Python = "/opt/conda/envs/unacorm_env/bin/python"
$Here = $PSScriptRoot
$TestData = Join-Path (Split-Path $Here) "Custom_Data"
$Source = Join-Path (Split-Path $Here) "Source"
$Results = Join-Path $Here "results"
# Numbers must be written with a point for Python, also on a German Windows
$Invariant = [System.Globalization.CultureInfo]::InvariantCulture

function Get-LatestResult {
    if (Test-Path $Results) {
        Get-ChildItem $Results -Directory | Sort-Object LastWriteTime | Select-Object -Last 1
    }
}

if ($Status -or $Stop) {
    $Latest = Get-LatestResult
    if (-not $Latest) { Write-Host "There is no test yet."; exit 1 }
    if ($Stop) {
        New-Item -ItemType File -Force (Join-Path $Latest.FullName "STOP") | Out-Null
        Write-Host "The test stops after the current run and then draws the graphs."
    }
    Write-Host "$($Latest.Name):"
    Get-Content (Join-Path $Latest.FullName "log.txt") -Tail 15 -Encoding utf8
    exit 0
}

$Running = docker ps --filter "name=^$Container$" --format "{{.Names}}"
if ($Running -ne $Container) {
    Write-Host "The container '$Container' is not running. Start Docker Desktop, then run: docker start $Container"
    exit 1
}

# The container has its own copy of Source. Copy the error modules, so that
# your latest changes are tested.
foreach ($Name in "simulate_errors.py", "simulate_errors_ts_tv.py", "simulate_errors_markov.py") {
    docker cp --quiet (Join-Path $Source $Name) "${Container}:/app/Source/$Name"
    if ($LASTEXITCODE -ne 0) { Write-Host "Could not copy $Name into the container."; exit 1 }
}

if ($Check) {
    docker exec -w /app/Error_Model_Tests $Container $Python /app/Error_Model_Tests/test_markov.py
    $First = $LASTEXITCODE
    docker exec -w /app/Error_Model_Tests $Container $Python /app/Error_Model_Tests/test_runner.py
    exit ($First + $LASTEXITCODE)
}

if (-not $Resume) {
    if (-not $File) {
        $Files = @(Get-ChildItem $TestData -File | Sort-Object Name)
        for ($i = 0; $i -lt $Files.Count; $i++) {
            Write-Host ("{0,3}  {1}  ({2:N0} KB)" -f ($i + 1), $Files[$i].Name, ($Files[$i].Length / 1KB))
        }
        $Number = 0
        $Answer = Read-Host "Number of the file to test"
        if (-not [int]::TryParse($Answer, [ref]$Number) -or $Number -lt 1 -or $Number -gt $Files.Count) {
            Write-Host "That is not a number from the list."; exit 1
        }
        $File = $Files[$Number - 1].Name
    }
    if (-not (Test-Path -LiteralPath (Join-Path $TestData $File) -PathType Leaf)) {
        Write-Host "File not found: $(Join-Path $TestData $File)"; exit 1
    }
}

$Options = @()
if ($Resume) { $Options += "--resume", (Split-Path $Resume -Leaf) } else { $Options += "--file", $File.Replace("\", "/") }
if ($Codecs) { $Options += "--codecs", $Codecs }
if ($Models) { $Options += "--models", $Models }
if ($Multipliers) { $Options += "--multipliers", $Multipliers }
if ($Years) { $Options += "--years", $Years }
if ($NoMesa) { $Options += "--no-mesa" }
if ($Strict) { $Options += "--strict" }
$Options += "--aeon-threads", $AeonThreads, "--runs", $Runs, "--seed", $Seed
$Options += "--max-hours", $MaxHours.ToString($Invariant)
$Options += "--timeout", $Timeout.ToString($Invariant), "--max-memory-gb", $MaxMemoryGB.ToString($Invariant)
$Options += "--mesa-max-minutes", $MesaMaxMinutes.ToString($Invariant)
$Script = "/app/Error_Model_Tests/run_overnight.py"
# The container's clock runs in UTC. Give it the local time for the log.
$Offset = [System.TimeZoneInfo]::Local.GetUtcOffset((Get-Date))
$Sign = if ($Offset.Ticks -ge 0) { "-" } else { "+" }  # reversed on Linux
$LocalTime = "LOC$Sign" + $Offset.ToString("hh\:mm")

if ($PlotOnly) {
    docker exec -e "TZ=$LocalTime" $Container $Python $Script @Options --plot-only
    exit $LASTEXITCODE
}

$Lock = docker exec $Container sh -c 'pgrep -f [r]un_overnight.py | head -1'
if ($Lock) { Write-Host "A test is already running. See: start.ps1 -Status"; exit 1 }

docker exec -d -e "TZ=$LocalTime" $Container $Python $Script @Options
if ($LASTEXITCODE -ne 0) { Write-Host "The test could not be started."; exit 1 }
Start-Sleep -Seconds 12
$Latest = Get-LatestResult
if (-not $Latest -or -not (Test-Path (Join-Path $Latest.FullName "log.txt"))) {
    Write-Host "The test has not written a log yet. Check again with: start.ps1 -Status"; exit 1
}
Write-Host "Test started. It keeps running if you close this window."
Write-Host "Keep the PC awake and don't use the UNACORM website until it is done."
Write-Host "Results: $($Latest.FullName)"
