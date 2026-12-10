#pragma once

namespace star {
// prepare_to_retry / do1_backup, with one reversible generation.
enum class GenerationAction { redo, retry, backup, stop };

inline GenerationAction recover_generation(bool remeshed,bool older_valid,int retries,
        int backups_in_a_row,double failed_dt,double prior_dt,double floor) {
    if(remeshed)return GenerationAction::redo;
    if(older_valid&&retries>=2&&backups_in_a_row<15&&prior_dt*.5>=floor)
        return GenerationAction::backup;
    if(retries>=32||failed_dt*.5<floor)return GenerationAction::stop;
    return GenerationAction::retry;
}
}
