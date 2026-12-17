#' imm: Integrated Movement Models for Animal Telemetry and Citizen-Science Data
#'
#' Tools for fitting integrated movement models (IMMs) that combine
#' individual animal telemetry (GPS tracks) with population-level
#' citizen-science data (e.g. eBird relative abundance) to estimate and
#' project population-level space use.
#'
#' @keywords internal
#' @importFrom graphics par plot points matplot
#' @importFrom stats approx dist na.omit quantile
#' @importFrom raster crs crop projectRaster aggregate values "values<-" mask
#'   nlayers cellFromXY xyFromCell ncell xFromCol yFromRow colFromCell
#'   rowFromCell
#' @importFrom sf st_coordinates st_transform st_as_sf st_crs st_bbox
#' @importFrom fda eval.basis create.bspline.basis
#' @importFrom mclust mclustBIC Mclust
"_PACKAGE"
