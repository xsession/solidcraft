//! Saves that a Multiphysics study of the model runs its flow on a graphics card (`gpu_refine`
//! on the study's model link: how many times finer than the grid the card's lattice is, 1 to
//! 16). Omitted when the study runs on the processor, so older designs are unchanged. The last
//! release warns about the newer format, opens the design and keeps the section it cannot read
//! when saving.
