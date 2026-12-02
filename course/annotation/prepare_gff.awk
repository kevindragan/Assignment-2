# Convert Phytozome feature identifiers to the conventions used by BCFtools csq.
# Coordinates, reference strand and CDS phase are copied without modification.
BEGIN { FS=OFS="\t"; print "##gff-version 3" }
!/^#/ && ($3=="gene" || $3=="mRNA" || $3=="CDS" || $3=="five_prime_UTR" || $3=="three_prime_UTR") {
  delete attr
  n=split($9, fields, ";")
  for (i=1; i<=n; i++) {
    k=index(fields[i],"=")
    if(k) attr[substr(fields[i],1,k-1)]=substr(fields[i],k+1)
  }
  if ($3=="gene") $9="ID=gene:" attr["ID"] ";Name=" attr["Name"] ";biotype=protein_coding"
  else if ($3=="mRNA") $9="ID=transcript:" attr["ID"] ";Parent=gene:" attr["Parent"] ";biotype=protein_coding"
  else $9="Parent=transcript:" attr["Parent"]
  print
}
