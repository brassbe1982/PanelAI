.onLoad <- function(libname, pkgname) {
  register_model_A()
  register_model_D()
  register_model_B()
  register_model_C()
  invisible(NULL)
}
