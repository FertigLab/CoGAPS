include { COGAPS_RDS2MTX } from '../../main'

workflow {
    inputs = channel.fromPath("${params.input}/*.rds", checkIfExists: true)
        .map { data -> tuple([id: data.baseName], data) }
    COGAPS_RDS2MTX(inputs)
}
