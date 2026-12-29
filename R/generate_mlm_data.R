#' @name generate_mlm_data
#' 
#' @title Simulate Data for Multivariate Linear Regression Models
#'
#' @description Add description here.
#' 
#' @export
#'
#' @seealso \link{mlm_full_data}, \link{mlm_summary_data}
#'
generate_mlm_full_data <- function (n, nvar, num_nonzero,
                                    variables_simulator = "decaying",
                                    coef_simulator = "+/-1",
                                    noise_simulator = "normal",
                                    intercept = 0, Z = NULL,
                                    num_duplicated = 0,
                                    num_useless = 0,
                                    num_missing = 0,
                                    n_test = 0) {

  # Check and process the inputs.
  # TO DO.

  # Outputs:
  # train, test.
  # X, y, b, e, pve
}

#' @rdname generate_mlm_data
#'
#' @export
#' 
generate_mlm_summary_data <- function (X, y) {

}
