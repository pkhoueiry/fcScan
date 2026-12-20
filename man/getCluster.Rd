\name{getCluster}
\alias{getCluster}
\title{Detect clusters of genomic features (i.e TFBS) in a specified window 
size and using user defined options}
\usage{
getCluster(x, w, c, overlap = 0, greedy = FALSE, seqnames = NULL, s = "*",
order = NULL, site_orientation = NULL, site_overlap = 0, 
cluster_by = "startsEnds", allow_clusters_overlap = FALSE, 
include_partial_sites = FALSE, partial_overlap_percentage= NULL, 
threads = 1, verbose = FALSE)

}
\description{
Given a data frame, a GRanges object, or a list of BED/VCF files, this
function looks for clusters of genomic features within a user-defined window
and satisfying user-defined categorical conditions.
}

\arguments{
    \item{x}{Vector of file names, a data frame, or a GRanges object}

    \item{w}{Non-negative integer window size}

    \item{c}{A vector of non-negative integer site counts. For data frame and
              GRanges inputs, name each count with its site name; for file
              inputs, unnamed counts are numbered automatically. A count of
              zero excludes that site from clusters}

    \item{overlap}{numeric; If negative, it will correspond to the maximum
                overlap allowed between consecutive clusters, if positive,
                it will correspond to the minimum gap allowed between
                consecutive clusters. The default is set to 0}

    \item{greedy}{logical; If FALSE, the formed clusters will
            contain the exact combination of sites defined in "c".
            If TRUE, clusters containing the condition and more will
            be labeled as TRUE as long as window size is below or equal
            the defined value. The default is set to FALSE}

    \item{seqnames}{character; seqname/chromosome to cluster on. 
    The default is set to NULL so the clustering 
    will be performed on all seqnames}

    \item{s}{character; The strand to cluster on. Can be "+", "-" or
                "*". The default is set to "*" which indicate both clusters}

    \item{order}{Vector specifying the desired site order within identified
                 clusters. Site names are matched exactly. When
                 \code{greedy = FALSE}, the number of occurrences of each
                 site in \code{order} must match its count in \code{c}.
                 The default is \code{NULL}, meaning order is not important}
                        
    \item{site_orientation}{vector; A vector containing the desired
                        orientation of the sites within the identified
                        clusters. The default is set to NULL}
                        
    \item{site_overlap}{Numeric; same as \code{overlap}, but for sites.
                    If negative, it will correspond to the maximum
                    overlap allowed between consecutive sites. If positive,
                    it will correspond to the minimum gap allowed between
                    consecutive sites. A gap equal to the specified threshold
                    is allowed. The default is 0}

    \item{cluster_by}{vector; A vector containing one clustering option.
                    A clustering option is the way in which sites in 
                    input data are scanned. For example, if we choose "starts",
                    the clustering begins at the start of the first site and 
                    it ends at the start of the last site within the window 
                    size. It can be "startsEnds", "endsStarts", "starts", 
                    "ends", or "middles". The default is set to "startsEnds"}

    \item{allow_clusters_overlap}{logical; This option can be only used when
                    "cluster_by" is assigned. It allows to control whether 
                    the user wants to have overlapping clusters or not. 
                    The default is FALSE}

    \item{include_partial_sites}{logical; This option can be only used in case
                    where the "cluster_by" choosen is "startsEnds" or "ends".
                    If it is set to TRUE, partially overlapping sites within 
                    window size (at the end of the cluster) are allowed. 
                    However, if it is set to FALSE, partially overlapping sites
                    are not included in the cluster found. 
                    The default is set to FALSE}

    \item{partial_overlap_percentage}{numeric; This option can be only used in 
                    case where the "cluster_by" choosen is "startsEnds" or 
                    "ends".
                    it ranges from 0 to 1. If it is set, partially overlapping
                    sites that overlap with the window size 
                    (at the end of the cluster) by this percentage are allowed.
                    However, if it is set to 0, it means that all partially 
                    overlapping sites are included in the cluster found 
                    regardless of the amount of overlap. 
                    The default is set to NULL}

    \item{threads}{integer; This option allows to run getCluster using multiple
                    threads. It is recommended to use it especially when the
                    input dataset used is large. When set to 0, getCluster 
                    checks the input dataset and uses the adequate number of 
                    threads to get the result faster. It can be set manually 
                    according to the available number of threads.
                    The default is set to 1}

    \item{verbose}{Logical; if \code{FALSE}, only clusters that pass all
                   conditions are returned. If \code{TRUE}, candidate
                   clusters that fail order, orientation, exclusion, or
                   site-overlap checks are also returned with a status.
                   The default is \code{FALSE}}
}

\details{
The function \emph{getCluster} will cluster coordinates based on a user defined
number of sites and window size.
The user needs to specify the condition for clustering, which is the
sites and the number of sites required in each cluster. The user can exclude 
sites from clusters. this should be specified also in the condition for
clustering.
the user can also set the distance required between consective clusters using 
the overlap argument. If overlap is a negative, this will represent the
maximum overlap allowed between clusters. If overlap is positive, this
means that the clusters should have a minimum gap of the given value.

The user can also choose to cluster on a specific strand by using the strand
option, and specific seqname by specifying the seqnames as an
argument.

\emph{c} must contain non-negative integer counts. A zero count marks the
corresponding site as excluded. Site names used for order and exclusion checks
are compared exactly, rather than as regular expressions or partial matches.
With \code{greedy = FALSE}, the per-site counts in \emph{order} must match
\emph{c}.

Sites are processed independently within each sequence name. A sequence with
fewer input sites than the total count requested in \emph{c} cannot contain a
cluster and is skipped. For complete sites, a distance equal to the window
size is allowed. Partial sites at the end of a cluster can be included with
\code{include_partial_sites = TRUE}; when
\code{partial_overlap_percentage} is supplied, it sets the minimum fraction
of the partial site that must fall within the window.

\emph{x} is a vector of files, a data frame, or a GRanges object.
When data frame is given as input, it should have 5 columns
\emph{seqnames start end strand site}. \emph{start} and \emph{end} column
need to be numeric or integer and the rest of the columns are of type
character.

The Greedy option controls if more sites are allowed in the
cluster. When set to TRUE, getCluster will return clusters containing
the required number of sites and more as long as the window size
condition is satisfied. When set to FALSE, getCluster will return
clusters containing the exact number of the required sites. Default is
set to FALSE.

\emph{order} allows the user to choose whether the clusters should contain
sites ordered in a certain way. When set to NULL, sites order is not
important.
When defined, the order of the sites in the cluster must abide by the
user defined order. Default is NULL.

\emph{cluster_by} is the way in which sites in input data are scanned.
For example, if we choose "starts", the clustering begins at the start
of the first site and it ends at the start of the last site within the 
window size. Also, if we choose "ends", the clustering begins at the end
of the first site and it ends at the end of the last site within the 
window size. It can be "startsEnds", "endsStarts", "starts", "ends", 
or "middles".
}

\examples{
x = data.frame(seqnames = rep("chr1", times = 16),
start = c(10,17,25,27,32,41,47,60,70,87,94,99,107,113,121,132),
end = c(15,20,30,35,40,48,55,68,75,93,100,105,113,120,130,135),
strand = rep("+", 16),
site = c("s1","s2","s2","s1","s2","s1","s1","s2",
"s1","s2","s2","s1","s2","s1","s1","s2"))

clusters = getCluster(x, w = 25, c = c("s1"=1,"s2"=2),
greedy = TRUE, overlap = -5, s = "+", order = c("s1","s2","s1"))

}


\value{
The returned value is a GRanges object containing the clusters.
If no cluster is found, the function returns NULL.
}

\author{

    Abdullah El-Kurdi

    Ghiwa Khalil  

    Georges Khazen

    Pierre Khoueiry
}
