# CTD Descriptors - Transition (with customized amino acid classification support)

This function calculates the Transition descriptor of the CTD
descriptors, with customized amino acid classification support.

## Usage

``` r
extractCTDTClass(x, aagroup1, aagroup2, aagroup3)
```

## Arguments

- x:

  A character vector, as the input protein sequence.

- aagroup1:

  A named list which contains the first group of customized amino acid
  classification. See example below.

- aagroup2:

  A named list which contains the second group of customized amino acid
  classification. See example below.

- aagroup3:

  A named list which contains the third group of customized amino acid
  classification. See example below.

## Value

A length `k * 3` named vector, `k` is the number of amino acid
properties used.

## Note

For this descriptor type, users need to intelligently evaluate the
underlying details of the descriptors provided, instead of using this
function with their data blindly. It would be wise to use some negative
and positive control comparisons where relevant to help guide
interpretation of the results.

## References

Inna Dubchak, Ilya Muchink, Stephen R. Holbrook and Sung-Hou Kim.
Prediction of protein folding class using global description of amino
acid sequence. *Proceedings of the National Academy of Sciences*. USA,
1995, 92, 8700-8704.

Inna Dubchak, Ilya Muchink, Christopher Mayor, Igor Dralyuk and Sung-Hou
Kim. Recognition of a Protein Fold in the Context of the SCOP
classification. *Proteins: Structure, Function and Genetics*, 1999, 35,
401-407.

## See also

See
[`extractCTDCClass`](https://nanx.me/protr/reference/extractCTDCClass.md)
and
[`extractCTDDClass`](https://nanx.me/protr/reference/extractCTDDClass.md)
for Composition and Distribution of the CTD descriptors with customized
amino acid classification support.

## Author

Nan Xiao \<<https://nanx.me>\>

## Examples

``` r
x <- readFASTA(system.file("protseq/P00750.fasta", package = "protr"))[[1]]

# using five customized amino acid property classification
group1 <- list(
  "hydrophobicity" = c("R", "K", "E", "D", "Q", "N"),
  "normwaalsvolume" = c("G", "A", "S", "T", "P", "D", "C"),
  "polarizability" = c("G", "A", "S", "D", "T"),
  "secondarystruct" = c("E", "A", "L", "M", "Q", "K", "R", "H"),
  "solventaccess" = c("A", "L", "F", "C", "G", "I", "V", "W")
)

group2 <- list(
  "hydrophobicity" = c("G", "A", "S", "T", "P", "H", "Y"),
  "normwaalsvolume" = c("N", "V", "E", "Q", "I", "L"),
  "polarizability" = c("C", "P", "N", "V", "E", "Q", "I", "L"),
  "secondarystruct" = c("V", "I", "Y", "C", "W", "F", "T"),
  "solventaccess" = c("R", "K", "Q", "E", "N", "D")
)

group3 <- list(
  "hydrophobicity" = c("C", "L", "V", "I", "M", "F", "W"),
  "normwaalsvolume" = c("M", "H", "K", "F", "R", "Y", "W"),
  "polarizability" = c("K", "M", "H", "F", "R", "Y", "W"),
  "secondarystruct" = c("G", "N", "P", "S", "D"),
  "solventaccess" = c("M", "S", "P", "T", "H", "Y")
)

extractCTDTClass(x, aagroup1 = group1, aagroup2 = group2, aagroup3 = group3)
#> prop1.Tr1221 prop1.Tr1331 prop1.Tr2332 prop2.Tr1221 prop2.Tr1331 prop2.Tr2332 
#>    0.2709447    0.1604278    0.2335116    0.2673797    0.2263815    0.1711230 
#> prop3.Tr1221 prop3.Tr1331 prop3.Tr2332 prop4.Tr1221 prop4.Tr1331 prop4.Tr2332 
#>    0.2727273    0.1515152    0.2459893    0.2192513    0.2281640    0.1586453 
#> prop5.Tr1221 prop5.Tr1331 prop5.Tr2332 
#>    0.2513369    0.2156863    0.1800357 
```
