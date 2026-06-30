## R CMD check results
0 errors | 0 warnings | 1 note

## Notes
1. checking for future file timestamps: unable to verify current time.
   This is a known issue on the OSC HPC cluster due to network restrictions.
   Not a package issue.

## Response to reviewer comments

### Examples wrapped in dontrun{}
All examples previously wrapped in \dontrun{} have been replaced with
fully executable synthetic examples using simulated patient data that
mimics the ORIEN AVATAR structure. No \dontrun{} or \donttest{} wrappers
remain in any exported function. All examples run successfully in under
5 seconds on standard hardware.

## Changes since last submission
- Replaced all \dontrun{} examples with runnable synthetic examples
- Replaced print()/cat() with message() in flagged files
- Fixed examples to write to tempdir() instead of user home filespace
- Expanded Description field
- Fixed broken GitHub URL to https://github.com/spakowiczlab/mec-tx

## Test environments
- Local: R 4.4.0, Red Hat Enterprise Linux 9.4, x86_64
- win-builder: R-devel, Windows Server 2022 x64

## Downstream dependencies
None (new submission)

