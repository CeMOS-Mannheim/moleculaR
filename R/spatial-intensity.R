# Rescale spatial intensities while reserving zero for empty spatstat pixels.
# Keep the historical 0.0001 offset and default output range of zero to ten.
.rescale <- function(obj, from = 0, to = 10) {
    if (identical(class(obj), "im")) {
        # offset the lowest value (zero) because it is reserved to pixels with empty points in spatstat
        minVal <- min(obj) - 0.0001

        im <- ((obj - minVal) / (max(obj) - minVal)) * (to - from) + from

        return(im)
    }

    if ("analytePointPattern" %in% class(obj)) {
        intens <- obj$marks$intensity

        # offset the lowest value (zero) because it is reserved to pixels with empty points in spatstat
        minVal <- min(intens) - 0.0001

        obj$marks$intensity <- ((intens - minVal) / (max(intens) - minVal)) * (to - from) + from

        return(obj)
    }
}
