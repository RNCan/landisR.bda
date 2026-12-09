\name{bda_parameter_schedule}
\alias{bda_parameter_schedule}
\title{Schedule Base BDA Parameter Changes}
\usage{bda_parameter_schedule(agents = NULL, species = NULL)}
\arguments{
\item{agents}{Optional data frame with a unique row per \code{year} and
  \code{agent}. Update any of \code{BDPCalibrator}, \code{OutbreakPattern},
  \code{Mean}, \code{StDev}, \code{MinInterval}, \code{MaxInterval},
  \code{MinROS}, \code{MaxROS}, \code{IntensityClass2_BDP} and
  \code{IntensityClass3_BDP}. The schedule also accepts \code{Sd},
  \code{IntensityClass2} and \code{IntensityClass3} as aliases.}
\item{species}{Optional data frame with a unique row per \code{year},
  \code{agent} and \code{species}. Update any of
  \code{minor_host_age}, \code{minor_host_srd},
  \code{secondary_host_age}, \code{secondary_host_srd},
  \code{primary_host_age}, \code{primary_host_srd},
  \code{resistant_host_age}, \code{resistant_host_vuln},
  \code{tolerant_host_age}, \code{tolerant_host_vuln},
  \code{vulnerable_host_age} and \code{vulnerable_host_vuln}.
  The species must already be configured for that agent in the initial
  host table. Host ages are whole years from 0 to 999. The six SRD and
  vulnerability coefficients range from 0 to 1.}
}
\description{
  Defines partial updates to agent and host parameters for a Base BDA simulation.
  Supply at least one table and at least one value to change per row.
}
\details{
  Simulation years are nonnegative integers. Updates take effect at the
  first Base BDA step on or after the year given and persist until replaced.
  For example, a change scheduled at year 15 applies at year 20 for a 10-year
  timestep. Absent columns and \code{NA} values retain the effective value.

  Schedule \code{Mean} and \code{StDev} before or when first selecting
  \code{CyclicNormal}, and \code{MinInterval} and \code{MaxInterval} before
  or when first selecting \code{CyclicUniform}, if the distribution was
  inactive in the initial settings. Once set, values for both distributions
  are remembered for future switches. The outbreak pattern and interval
  settings apply at the next draw. Year-zero changes apply before the first
  draw. Changes in ROS, thresholds, calibration and host properties affect
  the damage calculation as soon as the corresponding step runs.
}
\value{A schedule to pass as \code{parameter_schedule} to \code{bda_build()}
  or \code{bda_read()}.}
\seealso{\code{bda_build()}, \code{bda_read()}, \code{bda_prepare_coupling()}}
\examples{
schedule <- bda_parameter_schedule(
  agents = data.frame(year = c(15L, 35L), agent = "budworm",
    OutbreakPattern = c("CyclicNormal", NA), Mean = c(30, 25),
    StDev = c(4, NA), MaxROS = c(3L, NA)),
  species = data.frame(year = 15L, agent = "budworm", species = "ABIE.BAL",
    vulnerable_host_age = 45L, vulnerable_host_vuln = 0.80)
)
}
