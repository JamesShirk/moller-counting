# Replaying digitized data

## Required

* A build of [moller-dig](https://github.com/chandabindu/moller-dig/tree/master)
* A build of [remoll](https://github.com/JeffersonLab/remoll/)

## GEMS

The output from moller-dig is a ROOT tree with 5 branches

* moller.nstrips
* moller.module
* moller.strip
* moller.adc
* moller.samp

These are outlined in more detail in the digitizer README.

The Simulated decoder reconstructs the MPD like signal using simulated MPD (-3561 in cratemap). Manually add 7 zeroed channels to beginning of MPD signal to mimic seven floating strips in MOLLER mapping. Reconstructed encoded signal in MPD mapping so same MOLLER UV mapping could be used for mc and regular data.

### Example run command

`analyzer -b -q 'MOLLER-replay/replay/replay_moller_gem_dig.C("/home/jshirk/volatile/remolloutput/gem_dig_moller_pos1.root","/home/jshirk/volatile/remolloutput/gem_dig_moller_pos1_replayed.root","MOLLER-replay/DB/20261214",0,1000000,"diggem")'`

Run the analyzer using

1. Replay script `replay_moller_gem_dig.C`
2. On data (from output of moller-dig) `/home/jshirk/volatile/remolloutput/gem_dig_moller_pos1.root`
3. Write replayed data to `/home/jshirk/volatile/remolloutput/gem_dig_moller_pos1_replayed.root`
4. Use DBDIR `MOLLER-replay/DB/20261214`
5. First event `0`
6. N events `1000000`
7. DB prefix `diggem` (note, for MOLLERSimDecoder.cxx to understand it's a GEM, db prefix MUST contain "gem")


### DB params

*Note: right now the uoffset and voffset parameters must be inverted from what's used in real data taking*. Most parameters can remain the same. The positions outlined should be the geometric center of the detectors in global coordinates.