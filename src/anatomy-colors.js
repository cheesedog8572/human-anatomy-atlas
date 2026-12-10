const tissueColors = {
  bone: 0xe4d3b5,
  muscle: 0xa66457,
  skin: 0xc48e77,
  connective: 0xd1c0aa,
  cartilage: 0xc5bab1,
  artery: 0xa54e49,
  vein: 0x71404a,
  airway: 0xb69484,
  lung: 0xc48986,
  heart: 0x934f4b,
  heartValve: 0xd4bba2,
  gut: 0xbd897e,
  gland: 0xb88a75,
  pancreas: 0xc5a084,
  brain: 0xb9908a,
  nerve: 0xcebaa3,
  reproductive: 0xba897e,
  soft: 0xbb9183,
};

const organs = new Map([
  ['ORG-GALLBLADDER', 0x777a59],
  ['ORG-LEFT-KIDNEY', 0x985951],
  ['ORG-RIGHT-KIDNEY', 0x985951],
  ['LY-001', 0x85535b],
  ['DI-067', 0xaa7b70], // Ascending, transverse and descending colon.
  ['DI-068', 0xaa7b70],
  ['DI-069', 0xaa7b70],
  ['DI-071', 0xaa7b70],
  ['NE-100', tissueColors.nerve], // Corpus callosum.
  ['NE-113', tissueColors.nerve],
  ['SE-001', 0xd2bba9], // Cornea.
  ['SE-002', 0xd2bba9],
  ['SE-003', 0xe5dcd2], // Sclera.
  ['SE-004', 0xe5dcd2],
  ['SE-005', 0x785850], // Choroid.
  ['SE-006', 0x785850],
  ['SE-009', 0x836352], // Iris.
  ['SE-010', 0x836352],
  ['SE-011', 0xbb8067], // Retina.
  ['SE-012', 0xbb8067],
  ['SE-013', 0xe0cdaf], // Lens.
  ['SE-014', 0xe0cdaf],
  ['CV-036', tissueColors.heartValve],
  ['CV-037', tissueColors.heartValve],
  ['CV-038', tissueColors.heartValve],
  ['CV-039', tissueColors.heartValve],
]);

const organGroups = new Map([
  ['左肺', tissueColors.lung],
  ['右肺', tissueColors.lung],
  ['心脏', tissueColors.heart],
  ['呼吸系统', tissueColors.airway],
  ['呼吸道', tissueColors.airway],
  ['胃肠道', tissueColors.gut],
  ['消化道', tissueColors.gut],
  ['口腔及咽', 0xb47471],
  ['胰', tissueColors.pancreas],
  ['唾液腺', tissueColors.gland],
  ['内分泌', tissueColors.gland],
  ['内分泌系统', tissueColors.gland],
  ['免疫器官', tissueColors.gland],
  ['淋巴结群', tissueColors.gland],
  ['泌尿系统', 0xc4a190],
  ['脑', tissueColors.brain],
  ['脑干', tissueColors.brain],
  ['中枢神经系统', tissueColors.brain],
  ['脑神经', tissueColors.nerve],
  ['上颌恒牙', tissueColors.bone],
  ['下颌恒牙', tissueColors.bone],
  ['男性生殖器', tissueColors.reproductive],
  ['女性生殖', tissueColors.reproductive],
  ['生殖器官', tissueColors.reproductive],
  ['乳腺', tissueColors.gland],
]);

export function anatomyColor(layer, model) {
  if (layer === 'artery') {
    const isVein = model.subgroup?.includes('静脉') || /\b(vein|venous)\b/i.test(model.nameEn ?? '');
    return isVein ? tissueColors.vein : tissueColors.artery;
  }
  if (layer === 'joint') {
    const isCartilage = /cartilage|intervertebral disc|articular disc|interpubic disc|meniscus|labrum/i.test(model.nameEn ?? '');
    return isCartilage ? tissueColors.cartilage : tissueColors.connective;
  }
  if (layer === 'organ' || layer === 'female') {
    if (Number.isInteger(model.color)) return model.color;
    const id = model.id.replace(/^HRA-/, '');
    return organs.get(id) ?? organGroups.get(model.subgroup) ?? tissueColors.soft;
  }
  return tissueColors[layer];
}
