param(
    [Parameter(Mandatory=$true,Position=0)][string]$Install,
    [Parameter(Mandatory=$true,Position=1)][string]$Alignment,
    [Parameter(Mandatory=$true,Position=2)][string]$Output
)
$ErrorActionPreference = 'Stop'
foreach ($lib in 'Common','MsdialCore') {
    [Reflection.Assembly]::LoadFrom((Join-Path $Install ($lib + '.dll'))) | Out-Null
}
# The reader takes the logical .arf name and finds the .arf2 container and its
# _PeakProperties.arf sidecar. PowerShell cannot bind the spot's Id/ID aliases.
$file = [CompMs.MsdialCore.DataObj.AlignmentFileBean]::new()
$file.FilePath = $Alignment
$batch = [CompMs.MsdialCore.DataObj.AlignmentResultContainer]::Load($file)
if ($null -eq $batch) { throw "Cannot read MS-DIAL alignment $Alignment" }
$groupId = [CompMs.MsdialCore.DataObj.AlignmentSpotProperty].GetProperty('MasterAlignmentID')
$members = [CompMs.MsdialCore.DataObj.AlignmentSpotProperty].GetProperty('AlignedPeakProperties')
$writer = [IO.StreamWriter]::new($Output, $false, [Text.UTF8Encoding]::new($false))
try {
    $samples = $null
    foreach ($spot in $batch.AlignmentSpotProperties) {
        $peaks = @($members.GetValue($spot) | Sort-Object FileID)
        if (!$peaks.Count) { throw "Missing sample membership in $Alignment" }
        $names = $peaks.FileName -join "`t"
        if ($null -eq $samples) {
            $samples = $names
            $writer.WriteLine("alignment_master_id`t$samples")
        } elseif ($names -cne $samples) { throw "Inconsistent samples in $Alignment" }
        $writer.WriteLine(("{0}`t{1}" -f $groupId.GetValue($spot), ($peaks.MasterPeakID -join "`t")))
    }
} finally {
    $writer.Dispose()
}
