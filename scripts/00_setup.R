# Install missing project dependencies, without updating existing packages.
packages <- c('arrow','data.table','grpnet','lubridate')
missing <- packages[!vapply(packages,requireNamespace,quietly=TRUE,FUN.VALUE=logical(1))]
if(length(missing)) install.packages(missing,repos='https://cloud.r-project.org')
stopifnot(all(vapply(packages,requireNamespace,quietly=TRUE,FUN.VALUE=logical(1))))
print(setNames(vapply(packages,function(x)as.character(packageVersion(x)),character(1)),packages))
for(d in c('data/raw','data/processed','results','figures','report'))dir.create(d,recursive=TRUE,showWarnings=FALSE)
print(sessionInfo())
