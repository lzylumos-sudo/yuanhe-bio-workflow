[CmdletBinding()]
param([Parameter(Mandatory=$true)][string]$SourceKey, [string]$Destination=(Join-Path $env:USERPROFILE '.ssh\yuanhe_gpu_key'))
$ErrorActionPreference = 'Stop'
$source = (Get-Item -LiteralPath $SourceKey).FullName
$target = [IO.Path]::GetFullPath($Destination)
$parentDir = [IO.Path]::GetDirectoryName($target)
[IO.Directory]::CreateDirectory($parentDir) | Out-Null
$sid = [Security.Principal.WindowsIdentity]::GetCurrent().User
$acl = [Security.AccessControl.FileSecurity]::new()
$acl.SetOwner($sid)
$acl.SetAccessRuleProtection($true,$false)
$acl.AddAccessRule([Security.AccessControl.FileSystemAccessRule]::new($sid,'FullControl','Allow'))
if ([IO.File]::Exists($target)) {
    if ((Get-FileHash -LiteralPath $source).Hash -ne (Get-FileHash -LiteralPath $target).Hash) {
        throw 'A different key already exists at the destination.'
    }
    Set-Acl -LiteralPath $target -AclObject $acl
} else {
    $stage = Join-Path $parentDir ('.key-' + [Guid]::NewGuid().ToString('N'))
    try {
        $file = [IO.File]::Open($stage,'CreateNew','Write','None')
        $file.Dispose()
        Set-Acl -LiteralPath $stage -AclObject $acl
        $inputFile = [IO.File]::OpenRead($source)
        try {
            $file = [IO.File]::OpenWrite($stage)
            try { $inputFile.CopyTo($file) } finally { $file.Dispose() }
        } finally { $inputFile.Dispose() }
        [IO.File]::Move($stage,$target)
    } finally {
        if (Test-Path -LiteralPath $stage) { Remove-Item -LiteralPath $stage }
    }
}
Write-Output "Private key prepared at $target"
