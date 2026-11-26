param(
    [string]$PdfPath,
    [string]$OutputDir,
    [int]$Width = 1500
)

$ErrorActionPreference = 'Stop'
Add-Type -AssemblyName System.Runtime.WindowsRuntime
$null = [Windows.Storage.StorageFile, Windows.Storage, ContentType=WindowsRuntime]
$null = [Windows.Data.Pdf.PdfDocument, Windows.Data.Pdf, ContentType=WindowsRuntime]
$null = [Windows.Data.Pdf.PdfPageRenderOptions, Windows.Data.Pdf, ContentType=WindowsRuntime]
$null = [Windows.Storage.Streams.InMemoryRandomAccessStream, Windows.Storage.Streams, ContentType=WindowsRuntime]
$null = [Windows.Storage.Streams.DataReader, Windows.Storage.Streams, ContentType=WindowsRuntime]
$operationMethod = [System.WindowsRuntimeSystemExtensions].GetMethods() | Where-Object {
    $_.Name -eq 'AsTask' -and $_.IsGenericMethodDefinition -and $_.GetGenericArguments().Count -eq 1 -and $_.GetParameters().Count -eq 1 -and $_.GetParameters()[0].ParameterType.Name -eq 'IAsyncOperation`1'
} | Select-Object -First 1
$actionMethod = [System.WindowsRuntimeSystemExtensions].GetMethods() | Where-Object {
    $_.Name -eq 'AsTask' -and -not $_.IsGenericMethod -and $_.GetParameters().Count -eq 1 -and $_.GetParameters()[0].ParameterType.Name -eq 'IAsyncAction'
} | Select-Object -First 1

function Await-Operation($Operation, $ResultType) {
    $pending = $operationMethod.MakeGenericMethod($ResultType).Invoke($null, @($Operation))
    $pending.Wait()
    return $pending.Result
}

$resolvedPdf = (Resolve-Path -LiteralPath $PdfPath).Path
$null = New-Item -ItemType Directory -Path $OutputDir -Force
$resolvedOutput = (Resolve-Path -LiteralPath $OutputDir).Path
$file = Await-Operation ([Windows.Storage.StorageFile]::GetFileFromPathAsync($resolvedPdf)) ([Windows.Storage.StorageFile])
$document = Await-Operation ([Windows.Data.Pdf.PdfDocument]::LoadFromFileAsync($file)) ([Windows.Data.Pdf.PdfDocument])
Write-Output "PDF pages: $($document.PageCount)"
for ($i = 0; $i -lt $document.PageCount; $i++) {
    $page = $document.GetPage($i)
    $stream = [Windows.Storage.Streams.InMemoryRandomAccessStream]::new()
    $options = [Windows.Data.Pdf.PdfPageRenderOptions]::new()
    $options.DestinationWidth = $Width
    $pending = $actionMethod.Invoke($null, @($page.RenderToStreamAsync($stream, $options)))
    $pending.Wait()
    $reader = [Windows.Storage.Streams.DataReader]::new($stream.GetInputStreamAt(0))
    $null = Await-Operation ($reader.LoadAsync([uint32]$stream.Size)) ([uint32])
    $buffer = New-Object byte[] ([int]$stream.Size)
    $reader.ReadBytes($buffer)
    $target = Join-Path $resolvedOutput ('page_{0:D2}.png' -f ($i + 1))
    [System.IO.File]::WriteAllBytes($target, $buffer)
    $reader.Dispose()
    $stream.Dispose()
    $page.Dispose()
    if (($i + 1) % 5 -eq 0 -or $i -eq $document.PageCount - 1) {
        Write-Output ('Rendered {0}/{1}' -f ($i + 1), $document.PageCount)
    }
}
