// Mesh names and identifiers follow the BodyParts3D 4.0 English IS-A list.
// English naming follows FIPAT Terminologia Anatomica, 2nd ed., Part 2.
// Chinese naming follows 《人体解剖学名词》（第二版、定义版） terminology.

export const zones = [
  { id: 'shoulder', name: '肩带', en: 'Shoulder girdle' },
  { id: 'upper-arm', name: '上臂', en: 'Upper arm' },
  { id: 'forearm', name: '前臂', en: 'Forearm' },
  { id: 'hand', name: '手部', en: 'Hand' },
];

export const assetAttribution = {
  label: 'BodyParts3D, © The Database Center for Life Science licensed under CC Attribution 4.0 International',
  sourceUrl: 'https://dbarchive.biosciencedbc.jp/en/bodyparts3d/download.html',
  licenseUrl: 'https://creativecommons.org/licenses/by/4.0/',
  version: '4.0',
};

const entries = [
  {
    id: 'FMA13322', name: '锁骨', en: 'Clavicle', zone: 'shoulder',
    aliases: ['collarbone', 'right collarbone'],
    description: '位于胸廓上方。内侧端与胸骨相接，外侧端与肩胛骨的肩峰相接。',
  },
  {
    id: 'FMA13395', name: '肩胛骨', en: 'Scapula', zone: 'shoulder',
    aliases: ['肩胛', '胛骨', 'shoulder blade', 'right shoulder blade'],
    description: '位于胸廓后外侧的三角形扁骨。外侧角的关节盂与肱骨头构成肩关节。',
  },
  {
    id: 'FMA23130', name: '肱骨', en: 'Humerus', zone: 'upper-arm',
    aliases: ['上臂骨', '右上臂骨', 'upper arm bone', 'right upper arm bone'],
    description: '上臂的长骨。近端与肩胛骨构成肩关节，远端与桡骨、尺骨共同构成肘关节。',
  },
  {
    id: 'FMA23464', name: '桡骨', en: 'Radius', zone: 'forearm',
    aliases: ['挠骨', '右挠骨', 'radial bone', 'right radial bone'],
    description: '位于前臂的拇指侧。近端参与肘关节，远端与手舟骨、月骨相接。',
  },
  {
    id: 'FMA23467', name: '尺骨', en: 'Ulna', zone: 'forearm',
    aliases: ['肘骨', 'ulnar bone', 'right ulnar bone'],
    description: '位于前臂的小指侧。近端的鹰嘴形成肘后方可触及的骨性突起。',
  },
  {
    id: 'FMA24435', name: '手舟骨', en: 'Scaphoid bone', zone: 'hand', subgroup: 'carpal',
    aliases: ['舟骨', '腕舟骨', '右舟骨', '右腕舟骨', 'scaphoid', 'right scaphoid'],
    description: '位于腕骨近侧列的拇指侧，与桡骨远端相接。',
  },
  {
    id: 'FMA24437', name: '月骨', en: 'Lunate bone', zone: 'hand', subgroup: 'carpal',
    aliases: ['月状骨', 'lunate', 'right lunate', 'semilunar bone'],
    description: '位于腕骨近侧列，在手舟骨和三角骨之间，与桡骨远端相接。',
  },
  {
    id: 'FMA24439', name: '三角骨', en: 'Triquetrum bone', zone: 'hand', subgroup: 'carpal',
    aliases: ['腕三角骨', 'triquetrum', 'triquetral', 'right triquetral', 'triquetral bone'],
    description: '位于腕骨近侧列的尺侧，掌侧与豌豆骨相接。',
  },
  {
    id: 'FMA24441', name: '豌豆骨', en: 'Pisiform bone', zone: 'hand', subgroup: 'carpal',
    aliases: ['豆骨', 'pisiform', 'right pisiform'],
    description: '位于三角骨掌侧，是尺侧腕屈肌腱内的籽骨。',
  },
  {
    id: 'FMA24443', name: '大多角骨', en: 'Trapezium bone', zone: 'hand', subgroup: 'carpal',
    aliases: ['trapezium', 'right trapezium', 'greater multangular bone'],
    description: '位于腕骨远侧列的拇指侧，与第一掌骨构成拇指的腕掌关节。',
  },
  {
    id: 'FMA23725', name: '小多角骨', en: 'Trapezoid bone', zone: 'hand', subgroup: 'carpal',
    aliases: ['trapezoid', 'right trapezoid', 'lesser multangular bone'],
    description: '位于腕骨远侧列，在大多角骨和头状骨之间，远侧与第二掌骨相接。',
  },
  {
    id: 'FMA24446', name: '头状骨', en: 'Capitate bone', zone: 'hand', subgroup: 'carpal',
    aliases: ['capitate', 'right capitate'],
    description: '位于腕骨远侧列中央，远侧主要与第三掌骨相接。',
  },
  {
    id: 'FMA24448', name: '钩骨', en: 'Hamate bone', zone: 'hand', subgroup: 'carpal',
    aliases: ['钩状骨', 'hamate', 'right hamate'],
    description: '位于腕骨远侧列的尺侧，掌侧有钩骨钩，远侧与第四、第五掌骨相接。',
  },
  {
    id: 'FMA24464', name: '第一掌骨', en: 'First metacarpal bone', zone: 'hand', subgroup: 'metacarpal',
    aliases: ['第1掌骨', '右第1掌骨', '拇指掌骨', 'metacarpal I', 'metacarpal 1', '1st metacarpal'],
    description: '位于拇指根部，介于大多角骨与拇指近节指骨之间。',
  },
  {
    id: 'FMA24466', name: '第二掌骨', en: 'Second metacarpal bone', zone: 'hand', subgroup: 'metacarpal',
    aliases: ['第2掌骨', '右第2掌骨', '食指掌骨', 'metacarpal II', 'metacarpal 2', '2nd metacarpal'],
    description: '位于食指根部，连接腕骨与食指近节指骨，基底主要与小多角骨相接。',
  },
  {
    id: 'FMA24468', name: '第三掌骨', en: 'Third metacarpal bone', zone: 'hand', subgroup: 'metacarpal',
    aliases: ['第3掌骨', '右第3掌骨', '中指掌骨', 'metacarpal III', 'metacarpal 3', '3rd metacarpal'],
    description: '位于中指根部，连接腕骨与中指近节指骨，基底主要与头状骨相接。',
  },
  {
    id: 'FMA24470', name: '第四掌骨', en: 'Fourth metacarpal bone', zone: 'hand', subgroup: 'metacarpal',
    aliases: ['第4掌骨', '右第4掌骨', '无名指掌骨', '环指掌骨', 'metacarpal IV', 'metacarpal 4', '4th metacarpal'],
    description: '位于无名指根部，连接腕骨与无名指近节指骨，基底与钩骨相接。',
  },
  {
    id: 'FMA24472', name: '第五掌骨', en: 'Fifth metacarpal bone', zone: 'hand', subgroup: 'metacarpal',
    aliases: ['第5掌骨', '右第5掌骨', '小指掌骨', 'metacarpal V', 'metacarpal 5', '5th metacarpal'],
    description: '位于小指根部，介于钩骨与小指近节指骨之间。',
  },
  {
    id: 'FMA24450', name: '拇指近节指骨', en: 'Proximal phalanx of thumb', zone: 'hand', subgroup: 'phalanges',
    aliases: ['拇指近节', '大拇指近节指骨', 'proximal phalanx of right thumb'],
    description: '拇指两块指骨中靠近手掌的一块，连接第一掌骨和拇指远节指骨。',
  },
  {
    id: 'FMA24459', name: '拇指远节指骨', en: 'Distal phalanx of thumb', zone: 'hand', subgroup: 'phalanges',
    aliases: ['拇指远节', '拇指末节指骨', '大拇指远节指骨', 'distal phalanx of right thumb'],
    description: '位于拇指指尖，与拇指近节指骨相接。',
  },
  {
    id: 'FMA24451', name: '食指近节指骨', en: 'Proximal phalanx of index finger', zone: 'hand', subgroup: 'phalanges',
    aliases: ['食指近节', 'proximal phalanx of right index finger'],
    description: '位于食指根部，连接第二掌骨和食指中节指骨。',
  },
  {
    id: 'FMA24455', name: '食指中节指骨', en: 'Middle phalanx of index finger', zone: 'hand', subgroup: 'phalanges',
    aliases: ['食指中节', 'middle phalanx of right index finger'],
    description: '位于食指近节与远节指骨之间。',
  },
  {
    id: 'FMA24460', name: '食指远节指骨', en: 'Distal phalanx of index finger', zone: 'hand', subgroup: 'phalanges',
    aliases: ['食指远节', '食指末节指骨', 'distal phalanx of right index finger'],
    description: '位于食指指尖，与食指中节指骨相接。',
  },
  {
    id: 'FMA24452', name: '中指近节指骨', en: 'Proximal phalanx of middle finger', zone: 'hand', subgroup: 'phalanges',
    aliases: ['中指近节', 'proximal phalanx of right middle finger'],
    description: '位于中指根部，连接第三掌骨和中指中节指骨。',
  },
  {
    id: 'FMA24456', name: '中指中节指骨', en: 'Middle phalanx of middle finger', zone: 'hand', subgroup: 'phalanges',
    aliases: ['中指中节', 'middle phalanx of right middle finger'],
    description: '位于中指近节与远节指骨之间。',
  },
  {
    id: 'FMA24461', name: '中指远节指骨', en: 'Distal phalanx of middle finger', zone: 'hand', subgroup: 'phalanges',
    aliases: ['中指远节', '中指末节指骨', 'distal phalanx of right middle finger'],
    description: '位于中指指尖，与中指中节指骨相接。',
  },
  {
    id: 'FMA24453', name: '无名指近节指骨', en: 'Proximal phalanx of ring finger', zone: 'hand', subgroup: 'phalanges',
    aliases: ['无名指近节', '环指近节指骨', '右环指近节指骨', 'proximal phalanx of right ring finger'],
    description: '位于无名指根部，连接第四掌骨和无名指中节指骨。',
  },
  {
    id: 'FMA24457', name: '无名指中节指骨', en: 'Middle phalanx of ring finger', zone: 'hand', subgroup: 'phalanges',
    aliases: ['无名指中节', '环指中节指骨', '右环指中节指骨', 'middle phalanx of right ring finger'],
    description: '位于无名指近节与远节指骨之间。',
  },
  {
    id: 'FMA24462', name: '无名指远节指骨', en: 'Distal phalanx of ring finger', zone: 'hand', subgroup: 'phalanges',
    aliases: ['无名指远节', '无名指末节指骨', '环指远节指骨', '右环指远节指骨', 'distal phalanx of right ring finger'],
    description: '位于无名指指尖，与无名指中节指骨相接。',
  },
  {
    id: 'FMA24454', name: '小指近节指骨', en: 'Proximal phalanx of little finger', zone: 'hand', subgroup: 'phalanges',
    aliases: ['小指近节', '小拇指近节指骨', 'proximal phalanx of right little finger', 'proximal phalanx of pinky'],
    description: '位于小指根部，连接第五掌骨和小指中节指骨。',
  },
  {
    id: 'FMA24458', name: '小指中节指骨', en: 'Middle phalanx of little finger', zone: 'hand', subgroup: 'phalanges',
    aliases: ['小指中节', '小拇指中节指骨', 'middle phalanx of right little finger', 'middle phalanx of pinky'],
    description: '位于小指近节与远节指骨之间。',
  },
  {
    id: 'FMA24463', name: '小指远节指骨', en: 'Distal phalanx of little finger', zone: 'hand', subgroup: 'phalanges',
    aliases: ['小指远节', '小指末节指骨', '小拇指远节指骨', 'distal phalanx of right little finger', 'distal phalanx of pinky'],
    description: '位于小指指尖，与小指中节指骨相接。',
  },
];

export const bones = entries.map((bone) => {
  const aliases = [
    `右${bone.name}`,
    `右侧${bone.name}`,
    `right ${bone.en.toLowerCase()}`,
    ...bone.aliases,
  ];

  if (bone.zone === 'hand') {
    aliases.push(`右手${bone.name}`);
  }

  return { ...bone, aliases };
});
