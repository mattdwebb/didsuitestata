param(
    [Parameter(Mandatory=$true)][string]$Checkpoint,
    [Parameter(Mandatory=$true)][string]$StataExe,
    [Parameter(Mandatory=$true)][string]$PreparedDirectory,
    [switch]$Resume,
    [ValidateRange(1,8)][int]$Workers=1,
    [Parameter(Mandatory=$true)][string]$StatusFile
)
$ErrorActionPreference='Stop'
$supervisorStartedUtc=[DateTime]::UtcNow
$owned=@()
$jobLock=$null
$savedEnvironment=@{}
$threads=@('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS','VECLIB_MAXIMUM_THREADS')

function Get-Sha256([string]$Path) {
    $stream=$null
    $sha=[System.Security.Cryptography.SHA256]::Create()
    try {
        $stream=[System.IO.File]::OpenRead($Path)
        return [System.BitConverter]::ToString($sha.ComputeHash($stream)).Replace('-','').ToLowerInvariant()
    } finally {
        if($null -ne $stream) { $stream.Dispose() }
        $sha.Dispose()
    }
}

function Test-CommittedChunk([string]$Binary) {
    $sidecar=[System.IO.Path]::ChangeExtension($Binary,'sha256')
    if(-not [System.IO.File]::Exists($sidecar)) { throw 'Committed chunk has no payload checksum' }
    $expected=[System.IO.File]::ReadAllText($sidecar).Trim().ToLowerInvariant()
    if($expected -notmatch '^[0-9a-f]{64}$' -or (Get-Sha256 $Binary) -ne $expected) {
        throw 'Committed chunk payload checksum mismatch'
    }
}

function Write-AtomicText([string]$Path,[string]$Value) {
    $parent=[System.IO.Path]::GetDirectoryName($Path)
    if(-not [System.IO.Directory]::Exists($parent)) { throw 'Status directory does not exist' }
    $temporary=Join-Path $parent ('.pending-'+[guid]::NewGuid().ToString('N'))
    try {
        [System.IO.File]::WriteAllText($temporary,$Value,[System.Text.UTF8Encoding]::new($false))
        if([System.IO.File]::Exists($Path)) {
            [DiDSuiteRequestBytes]::Replace($temporary,$Path)
        } else {
            [System.IO.File]::Move($temporary,$Path)
        }
    } finally {
        if([System.IO.File]::Exists($temporary)) { [System.IO.File]::Delete($temporary) }
    }
}

function Read-ClosedLines([string]$Path) {
    $stream=$null
    $reader=$null
    try {
        $stream=[System.IO.File]::Open($Path,[System.IO.FileMode]::Open,
            [System.IO.FileAccess]::Read,[System.IO.FileShare]::None)
        $reader=[System.IO.StreamReader]::new($stream)
        $lines=[System.Collections.Generic.List[string]]::new()
        while(-not $reader.EndOfStream) { $lines.Add($reader.ReadLine()) }
        Write-Output -NoEnumerate $lines.ToArray()
    } catch [System.IO.IOException] {
        # A worker may have created the marker but not closed it yet.
        return $null
    } finally {
        if($null -ne $reader) { $reader.Dispose() }
        elseif($null -ne $stream) { $stream.Dispose() }
    }
}

Add-Type -TypeDefinition @'
using System;
using System.IO;
public static class DiDSuiteRequestBytes {
    public static void Replace(string temporary, string destination) {
        File.Replace(temporary, destination, null);
    }
    public static bool Equal(string left, string right) {
        using (var a = File.OpenRead(left)) using (var b = File.OpenRead(right)) {
            if (a.Length != b.Length) return false;
            byte[] x = new byte[65536], y = new byte[65536];
            int n;
            while ((n = a.Read(x, 0, x.Length)) > 0) {
                int read = 0;
                while (read < n) {
                    int m = b.Read(y, read, n-read);
                    if (m == 0) return false;
                    read += m;
                }
                for (int i=0; i<n; i++) if (x[i] != y[i]) return false;
            }
            return b.ReadByte() == -1;
        }
    }
}
'@

function Publish-ReadyChunks {
    if((Get-Sha256 $request) -ne $requestHash) {
        throw 'Request identity changed during execution'
    }
    foreach($ready in Get-ChildItem -LiteralPath $directory -Filter 'chunk*.ready' -File) {
        if($ready.Name -notmatch '^chunk([0-9]{6})\.ready$') { throw 'Invalid ready filename' }
        $index=[int]$Matches[1]
        $lines=Read-ClosedLines $ready.FullName
        if($null -eq $lines) { continue }
        if($lines.Count -ne 2 -or $lines[0].Trim().ToLowerInvariant() -ne $requestHash -or
           $lines[1].Trim() -ne [string]$index) { throw 'Chunk ready marker does not match the request' }
        $stem=$ready.Name.Substring(0,$ready.Name.Length-6)
        $binary=Join-Path $directory ($stem+'.bin')
        $temporary=Join-Path $directory ($stem+'.tmp')
        if(-not [System.IO.File]::Exists($binary)) {
            if(-not [System.IO.File]::Exists($temporary)) { throw 'Ready chunk has no temporary payload' }
            if((Get-Item -LiteralPath $temporary).Length -eq 0) { throw 'Ready chunk payload is empty' }
            # Sidecar first: a crash may leave a checksum without a committed
            # payload, which a retried unfinished chunk may safely replace.
            Write-AtomicText ([System.IO.Path]::ChangeExtension($binary,'sha256')) ((Get-Sha256 $temporary)+"`n")
            [System.IO.File]::Move($temporary,$binary)
        } else {
            Test-CommittedChunk $binary
        }
        [System.IO.File]::Delete($ready.FullName)
    }
}

try {
    $directory=[System.IO.Path]::GetFullPath($Checkpoint)
    [System.IO.Directory]::CreateDirectory($directory) | Out-Null
    $directory=(Resolve-Path -LiteralPath $directory).ProviderPath
    $executable=(Resolve-Path -LiteralPath $StataExe).ProviderPath
    $staging=(Resolve-Path -LiteralPath $PreparedDirectory).ProviderPath
    if(-not [System.IO.Directory]::Exists($directory)) { throw 'Checkpoint must be a directory' }
    if(-not [System.IO.Directory]::Exists($staging) -or $staging -eq $directory) { throw 'Preparation requires its own staging directory' }
    if($directory.Contains('"') -or $executable.Contains('"')) { throw 'Invalid quote in a path' }
    $StatusFile=[System.IO.Path]::GetFullPath($StatusFile)
    $request=Join-Path $directory 'request.bin'
    $stagedRequest=Join-Path $staging 'request.bin'
    if(-not [System.IO.File]::Exists($stagedRequest)) { throw 'Missing complete staged request identity' }
    $jobLock=[System.IO.File]::Open((Join-Path $directory 'job.lock'),
        [System.IO.FileMode]::OpenOrCreate,[System.IO.FileAccess]::ReadWrite,[System.IO.FileShare]::None)
    $existing=[System.IO.File]::Exists($request)
    if($existing) {
        if(-not $Resume) { throw 'Checkpoint already exists; request an explicit resume or a new directory' }
        if(-not [DiDSuiteRequestBytes]::Equal($request,$stagedRequest)) { throw 'Complete request identity mismatch' }
    } elseif($Resume) {
        throw 'Cannot resume a checkpoint without its complete request identity'
    }
    # A crashed supervisor may leave its children alive. Do not start overlapping
    # writers or terminate a process merely because its PID was reused.
    $workerRecord=Join-Path $directory 'workers.json'
    if([System.IO.File]::Exists($workerRecord)) {
        $previous=[System.IO.File]::ReadAllText($workerRecord) | ConvertFrom-Json
        foreach($record in @($previous.workers)) {
            $process=Get-Process -Id ([int]$record.pid) -ErrorAction SilentlyContinue
            if($null -ne $process) {
                $matchesStart=$process.StartTime.ToUniversalTime().ToString('o') -eq [string]$record.start_time_utc
                if($matchesStart) { throw 'A previous owned RI worker is still running; wait for it to exit before resuming' }
            }
        }
    }

    # Every canonical input mutation is inside the writer lock. Staging paths
    # belong to this invocation and contain the already-frozen source/data.
    $rootPrefix=$directory.TrimEnd([System.IO.Path]::DirectorySeparatorChar)+[System.IO.Path]::DirectorySeparatorChar
    foreach($inputFile in Get-ChildItem -LiteralPath $staging -Recurse -File) {
        $relative=$inputFile.FullName.Substring($staging.TrimEnd([System.IO.Path]::DirectorySeparatorChar).Length+1)
        if($relative -match '^(job\.lock|workers\.json|request\.sha256|stata\.sha256|cancel\.flag|chunk[0-9]+\.(bin|tmp|ready|sha256)|worker[0-9]+\.(status|log))$') {
            throw 'Staging directory contains output or control files'
        }
        $destination=[System.IO.Path]::GetFullPath((Join-Path $directory $relative))
        if(-not $destination.StartsWith($rootPrefix,[System.StringComparison]::OrdinalIgnoreCase)) { throw 'Staged path escapes checkpoint directory' }
        if($relative -eq 'request.bin' -and $existing) { continue }
        [System.IO.Directory]::CreateDirectory([System.IO.Path]::GetDirectoryName($destination)) | Out-Null
        [System.IO.File]::Copy($inputFile.FullName,$destination,$true)
    }
    $requestHash=Get-Sha256 $request
    $hashFile=Join-Path $directory 'request.sha256'
    if([System.IO.File]::Exists($hashFile) -and
       [System.IO.File]::ReadAllText($hashFile).Trim().ToLowerInvariant() -ne $requestHash) {
        throw 'Request checksum mismatch; refusing stale checkpoint reuse'
    }
    Write-AtomicText $hashFile ($requestHash+"`n")
    $stataHash=Get-Sha256 $executable
    $stataHashFile=Join-Path $directory 'stata.sha256'
    if([System.IO.File]::Exists($stataHashFile)) {
        if([System.IO.File]::ReadAllText($stataHashFile).Trim().ToLowerInvariant() -ne $stataHash) { throw 'Stata executable changed since checkpoint creation' }
    } elseif(@(Get-ChildItem -LiteralPath $directory -Filter 'chunk*.bin' -File).Count -gt 0) {
        throw 'Completed chunks lack a Stata executable identity'
    }
    Write-AtomicText $stataHashFile ($stataHash+"`n")
    foreach($binary in Get-ChildItem -LiteralPath $directory -Filter 'chunk*.bin' -File) {
        if($binary.Name -notmatch '^chunk[0-9]{6}\.bin$') { throw 'Invalid committed chunk filename' }
        Test-CommittedChunk $binary.FullName
    }

    $cancelFile=Join-Path $directory 'cancel.flag'
    if([System.IO.File]::Exists($cancelFile)) {
        if([System.IO.File]::GetLastWriteTimeUtc($cancelFile) -ge $supervisorStartedUtc) { throw 'Cancellation requested during startup' }
        [System.IO.File]::Delete($cancelFile)
    }
    if([System.IO.File]::Exists($StatusFile)) { [System.IO.File]::Delete($StatusFile) }
    foreach($ready in Get-ChildItem -LiteralPath $directory -Filter 'chunk*.ready' -File) {
        if($ready.Name -match '^chunk[0-9]{6}\.ready$') { [System.IO.File]::Delete($ready.FullName) }
    }
    for($worker=1;$worker -le $Workers;$worker++) {
        $script=Join-Path $directory ('worker'+$worker+'.do')
        if(-not [System.IO.File]::Exists($script)) { throw ('Missing worker script '+$worker) }
        $status=Join-Path $directory ('worker'+$worker+'.status')
        if([System.IO.File]::Exists($status)) { [System.IO.File]::Delete($status) }
    }
    foreach($key in $threads) {
        $savedEnvironment[$key]=[Environment]::GetEnvironmentVariable($key,'Process')
        [Environment]::SetEnvironmentVariable($key,'1','Process')
    }
    for($worker=1;$worker -le $Workers;$worker++) {
        $script=Join-Path $directory ('worker'+$worker+'.do')
        $process=Start-Process -FilePath $executable -ArgumentList @('/e','do',('"'+$script+'"')) `
            -WorkingDirectory $directory -WindowStyle Hidden -PassThru
        $owned+=@{number=$worker;process=$process;pid=$process.Id;
            start_time_utc=$process.StartTime.ToUniversalTime().ToString('o');verified=$false}
        $records=@($owned | ForEach-Object { @{worker=$_.number;pid=$_.pid;start_time_utc=$_.start_time_utc} })
        Write-AtomicText $workerRecord ((@{request_sha256=$requestHash;executable=$executable;workers=$records} | ConvertTo-Json -Depth 5)+"`n")
    }
    while($true) {
        if([System.IO.File]::Exists((Join-Path $directory 'cancel.flag'))) { throw 'Cancellation requested' }
        Publish-ReadyChunks
        $complete=0
        foreach($entry in $owned) {
            $entry.process.Refresh()
            $status=Join-Path $directory ('worker'+$entry.number+'.status')
            if([System.IO.File]::Exists($status)) {
                $statusLines=Read-ClosedLines $status
                if($null -ne $statusLines) {
                    $value=($statusLines -join ' ').Trim()
                    if($value.StartsWith('FAILED')) { throw ('Worker '+$entry.number+': '+$value) }
                }
            }
            if($entry.process.HasExited) {
                if(-not [System.IO.File]::Exists($status) -or [System.IO.File]::ReadAllText($status).Trim() -ne 'SUCCESS') {
                    throw ('Worker '+$entry.number+' exited without a SUCCESS completion record')
                }
                $complete++
            }
        }
        if($complete -eq $Workers) { break }
        Start-Sleep -Milliseconds 150
    }
    Publish-ReadyChunks
    foreach($binary in Get-ChildItem -LiteralPath $directory -Filter 'chunk*.bin' -File) {
        Test-CommittedChunk $binary.FullName
    }
    Write-AtomicText $StatusFile "SUCCESS`n"
    exit 0
} catch {
    $message=$_.Exception.Message -replace '[\r\n]+',' '
    foreach($entry in $owned) {
        try {
            $entry.process.Refresh()
            if(-not $entry.process.HasExited) { $entry.process.Kill(); $entry.process.WaitForExit() }
        } catch { }
    }
    if($StatusFile) {
        try { Write-AtomicText ([System.IO.Path]::GetFullPath($StatusFile)) ("FAILED "+$message+"`n") } catch { }
    }
    Write-Error $message -ErrorAction Continue
    exit 1
} finally {
    foreach($key in $savedEnvironment.Keys) { [Environment]::SetEnvironmentVariable($key,$savedEnvironment[$key],'Process') }
    if($null -ne $jobLock) { $jobLock.Dispose() }
    foreach($entry in $owned) { $entry.process.Dispose() }
}
